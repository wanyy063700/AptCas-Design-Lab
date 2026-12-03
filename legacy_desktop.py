# -*- coding: utf-8 -*-
"""Standalone AptCas Structure Edition GUI. No implicit installer or venv creation."""
from pathlib import Path
import copy,json,queue,threading,traceback,webbrowser,tempfile
import tkinter as tk
from tkinter import ttk,filedialog,messagebox,simpledialog
from aptcas.workflow import default_config,load_config,analyze,summary_rows,scan_selected
from aptcas.engines import capabilities
from aptcas.sequences import scan_edits,revcomp,clean_sequence,alignment_text
from aptcas.structure import analyze_structure
from aptcas.visual import geometry,RED,ORANGE,BLUE,GREY,svg_structure
from aptcas.export import result_zip,report_html,csv_bytes

HELP='''AptCas 0.5 — 原结构编辑器（兼容0.4）
小分子设计请打开顶部③工作区。\n\n操作顺序：\n1. A/B材料和A序列 → A窗口（1起始）→ B可留空自动互补。\n2. 每行一个候选：名称 | sub:8:A;ins:10:TT\n   sub:位置:替换序列；ins:在原B第几位之后:插入序列；del:起点:长度；replace:起点:长度:序列。\n   坐标都相对于未编辑REF的5′端，多个操作不会顺次移动坐标。\n3. 先生成并检查设计图。设计凸起不等于预测或实验形成。\n4. 安装ViennaRNA后同材料可做MFE/配对概率/试管浓度；混合材料选NUPACK4.1。\n5. 选择候选再做温度扫描。\n\n红字/下划线：错配或内部未配对；橙色：RNA G–U；灰色：外部未配对区。\n设计图只把WC/GU作为碱基对，其余位置构成未配对区。\n\n能量：MFE、集合自由能、结合ΔG分别保存，不混为一谈。\nVienna的pair probability来自cofold null ensemble，不是试管占有率。\nTm显示的是试管中AB/min(A总,B总)=0.5的温度扫描交点；多交点时不强行报告单一Tm。\n\n蛋白释放：1:1互斥简化模型，不含同源二聚体/Cas/直接诱导解离，只有给Kd才能计算。时间还需要两个kon。\n核酸竞争：A B I及六种二聚体终点；不是toehold微观动力学。\n\n保留0.4配置和编辑规则；小分子工作区使用独立0.5配置。\n没有引擎时能编辑/画设计结构/导出；能量和预测结构显示NA，不能当作弱结合。\n具体测试范围见TEST_REPORT.md。'''

class App(tk.Tk):
    def __init__(self):
        super().__init__();self.title('AptCas Design Lab 0.5 | Small-Molecule Aptamer Edition');self.geometry('1450x930');self.minsize(1100,720)
        self.config_data=default_config();self.result=None;self.melting={};self.q=queue.Queue();self.vars={};self.texts={};self.busy=False
        self._build();self.set_config(self.config_data);self.after(100,self.poll)
    def _build(self):
        sty=ttk.Style(self)
        if 'clam' in sty.theme_names():sty.theme_use('clam')
        sty.configure('Treeview',rowheight=25);sty.configure('Title.TLabel',font=('TkDefaultFont',17,'bold'))
        head=ttk.Frame(self,padding=10);head.pack(fill='x')
        ttk.Label(head,text='AptCas Lab 0.5',style='Title.TLabel').pack(side='left')
        ttk.Label(head,text='  DNA / RNA · Bulge / Internal loop · MODEL OUTPUTS',foreground='#526577').pack(side='left')
        for label,cmd in [('载入配置',self.load),('保存配置',self.save),('导出结果ZIP',self.export),('打开HTML报告',self.open_report)]:ttk.Button(head,text=label,command=cmd).pack(side='right',padx=3)
        tools=ttk.Frame(self,padding=(10,0,10,8));tools.pack(fill='x')
        self.analyze_btn=ttk.Button(tools,text='① 生成候选 / 计算结构',command=self.run);self.analyze_btn.pack(side='left')
        self.melt_btn=ttk.Button(tools,text='② 选中候选温度扫描',command=self.melt);self.melt_btn.pack(side='left',padx=5)
        ttk.Button(tools,text='③ 小分子 / Blocker筛选',command=self.open_small).pack(side='left',padx=5)
        ttk.Button(tools,text='检查计算引擎',command=self.check_engine).pack(side='left')
        ttk.Button(tools,text='编辑完整JSON',command=self.json_editor).pack(side='left',padx=5)
        self.demo=tk.StringVar(value='DNA');ttk.Combobox(tools,textvariable=self.demo,values=['DNA','RNA','mixed'],width=9,state='readonly').pack(side='left',padx=(10,3))
        ttk.Button(tools,text='载入演示',command=self.load_demo).pack(side='left')
        self.status=tk.StringVar(value='MODEL / UNVALIDATED · 先确认材料、窗口和条件，再生成。')
        ttk.Label(tools,textvariable=self.status).pack(side='left',padx=10)
        pane=ttk.Panedwindow(self,orient='horizontal');pane.pack(fill='both',expand=True,padx=10,pady=5)
        left=ttk.Frame(pane,width=355);right=ttk.Frame(pane);pane.add(left,weight=0);pane.add(right,weight=1)
        nb=ttk.Notebook(left);nb.pack(fill='both',expand=True)
        f1=self.scroll_page(nb,'序列/编辑');f2=self.scroll_page(nb,'条件/引擎');f3=self.scroll_page(nb,'Cas');f4=self.scroll_page(nb,'释放模型')
        self.field(f1,'A材料','a_material','combo',['DNA','RNA']);self.field(f1,'B材料','b_material','combo',['DNA','RNA'])
        self.text_field(f1,'A序列 5′→3′（仅未修饰ACGT或ACGU）','a_sequence',4)
        self.text_field(f1,'已有B 5′→3′（可空，作为INPUT单列）','b_sequence',3)
        self.field(f1,'A窗口起点（1起始）','a_start1','int');self.field(f1,'A窗口长度 nt','binding_length','int')
        self.text_field(f1,'编辑批次：每行 名称 | 编辑操作','edits',10)
        ttk.Label(f1,text='ins:10:TT = 原B第10位之后插入TT\n所有操作均用REF原始5′坐标。',wraplength=325).pack(anchor='w',padx=7,pady=5)
        ttk.Button(f1,text='生成位点扫描列表…',command=self.scan_dialog).pack(fill='x',padx=7)
        ttk.Button(f1,text='指定选中候选dot-bracket…',command=self.edit_structure).pack(fill='x',padx=7,pady=5)
        self.field(f2,'结构引擎','backend','combo',['auto','vienna','none'])
        self.field(f2,'计算结构能量/预测','calculate_structures','bool')
        for label,key in [('温度 °C','celsius'),('Na/单价盐 M','sodium_M'),('Mg M','magnesium_M'),('A总浓度 nM','a_nM'),('B总浓度 nM','b_nM')]:self.field(f2,label,'conditions.'+key,'float')
        self.field(f2,'明确允许参考条件（非实际介质预测）','conditions.allow_reference','bool')
        ttk.Label(f2,text='Vienna：DNA/DNA或RNA/RNA，当前接口不含Mg效应。\nNUPACK4.1：支持DNA/RNA混合；RNA/混合仅Mg=0。\n不支持的条件会阻止计算，不会忽略条件。',wraplength=320).pack(anchor='w',padx=7,pady=12)
        self.field(f3,'生成guide','guide_enabled','bool')
        self.field(f3,'Cas配置','cas_profile','combo',['LbCas12a','AsCas12a','AacCas12b','LwaCas13a'])
        self.field(f3,'Activator来源','activator_source','combo',['blocker','independent'])
        self.field(f3,'Activator类型','activator_type','combo',['ssDNA','dsDNA','ssRNA'])
        self.field(f3,'独立Activator材料','activator_material','combo',['DNA','RNA'])
        self.text_field(f3,'独立Activator（仅independent使用）','independent_activator',3)
        self.field(f3,'Reporter类型','reporter','combo',['ssDNA','ssRNA'])
        self.field(f3,'spacer长度','spacer_length','int');self.field(f3,'ss靶窗口起点','activator_start1','int')
        self.field(f3,'guide模式','guide_mode','combo',['redesign','fixed'])
        self.text_field(f3,'固定spacer RNA（空=参考链设计一次）','fixed_spacer',3)
        self.field(f3,'固定模式靶区长度（可空；含插入时调整）','fixed_target_length','optional_int')
        self.text_field(f3,'自定义RNA模板（可空；含{spacer}）','guide_template',3)
        ttk.Button(f3,text='应用Cas默认长度 / reporter',command=self.cas_defaults).pack(fill='x',padx=7,pady=5)
        self.field(f4,'机制','mechanism','combo',['hybridization','protein_competition','strand_exchange'])
        for lab,key in [('蛋白总浓度 nM','protein_nM'),('蛋白Kd nM（未知留空）','protein_kd_nM'),('实测KdB nM（仅指定候选）','measured_kdb_nM')]:self.field(f4,lab,key,'optional_float')
        self.field(f4,'实测KdB对应候选名','measured_kdb_candidate','str');self.field(f4,'Kd来源/备注','kd_source','str')
        self.field(f4,'蛋白模型时间计算','enable_kinetics','bool')
        for lab,key in [('kon,B M⁻¹s⁻¹','kon_b'),('kon,P M⁻¹s⁻¹','kon_p'),('观察时间秒','time_s')]:self.field(f4,lab,key,'optional_float')
        self.field(f4,'入侵链材料','invader_material','combo',['DNA','RNA'])
        self.text_field(f4,'核酸竞争入侵链I 5′→3′','invader_sequence',3);self.field(f4,'入侵链I总浓度 nM','invader_nM','float')
        ttk.Label(f4,text='序列不提供蛋白Kd或kon。\n模型终点和时间效率不是实验验证。',wraplength=320).pack(anchor='w',padx=7,pady=7)
        # Right: candidates and inspectors.
        grid=ttk.Frame(right);grid.pack(fill='x')
        cols=('Candidate','Length_nt','Designed_bulges','Designed_internal_loops','Predicted_bulges','AB_MFE_kcal_mol','AB_equilibrium_nM')
        self.tree=ttk.Treeview(grid,columns=cols,show='headings',height=8,selectmode='browse')
        headings=['候选','nt','设计凸起','设计内环','预测凸起','MFE kcal/mol','AB nM']
        for c,t in zip(cols,headings):self.tree.heading(c,text=t);self.tree.column(c,width=115 if c=='Candidate' else 90,anchor='center')
        sy=ttk.Scrollbar(grid,orient='vertical',command=self.tree.yview);self.tree.configure(yscrollcommand=sy.set)
        sy.pack(side='right',fill='y');self.tree.pack(fill='x',expand=True);self.tree.bind('<<TreeviewSelect>>',lambda e:self.select())
        self.nb=ttk.Notebook(right);self.nb.pack(fill='both',expand=True,pady=7)
        graph=ttk.Frame(self.nb);self.nb.add(graph,text='结构可视化')
        bar=ttk.Frame(graph);bar.pack(fill='x')
        self.view=tk.StringVar(value='设计结构');cb=ttk.Combobox(bar,textvariable=self.view,values=['设计结构','预测AB','单体A','单体B','AA二聚体','BB二聚体'],state='readonly',width=16);cb.pack(side='left',padx=5);cb.bind('<<ComboboxSelected>>',lambda e:self.draw())
        ttk.Button(bar,text='导出当前SVG',command=self.save_svg).pack(side='left')
        ttk.Button(bar,text='复制B（5′→3′）',command=self.copy_b).pack(side='left',padx=5)
        self.canvas=tk.Canvas(graph,background='white',highlightthickness=0);self.canvas.pack(fill='both',expand=True);self.canvas.bind('<Configure>',lambda e:self.draw())
        self.altext=self.add_text_tab('AB / Guide 对齐');self.altext.tag_configure('bad',foreground=RED,underline=1);self.altext.tag_configure('gu',foreground=ORANGE,underline=1);self.altext.tag_configure('wc',foreground=BLUE)
        self.detail=self.add_text_tab('数值 / 条件 / 状态');self.pair_text=self.add_text_tab('配对概率 / 范围');self.help=self.add_text_tab('操作说明');self.help.insert('1.0',HELP)
        self.plot_host=ttk.Frame(self.nb);self.nb.add(self.plot_host,text='温度 / 时间曲线');self.plot_canvas=None
    def scroll_page(self,notebook,title):
        host=ttk.Frame(notebook);notebook.add(host,text=title);can=tk.Canvas(host,width=345,highlightthickness=0)
        sc=ttk.Scrollbar(host,orient='vertical',command=can.yview);can.configure(yscrollcommand=sc.set);sc.pack(side='right',fill='y');can.pack(fill='both',expand=True)
        f=ttk.Frame(can);w=can.create_window((0,0),window=f,anchor='nw');f.bind('<Configure>',lambda e:can.configure(scrollregion=can.bbox('all')));can.bind('<Configure>',lambda e:can.itemconfigure(w,width=e.width));return f
    def field(self,f,label,key,kind='str',choices=None):
        row=ttk.Frame(f,padding=(7,4));row.pack(fill='x');v=tk.BooleanVar() if kind=='bool' else tk.StringVar();self.vars[key]=(v,kind)
        if kind=='bool':ttk.Checkbutton(row,text=label,variable=v).pack(anchor='w');return
        ttk.Label(row,text=label,wraplength=310).pack(anchor='w')
        if kind=='combo':ttk.Combobox(row,textvariable=v,values=choices,state='readonly').pack(fill='x')
        else:ttk.Entry(row,textvariable=v).pack(fill='x')
    def text_field(self,f,label,key,height):
        row=ttk.Frame(f,padding=(7,4));row.pack(fill='x');ttk.Label(row,text=label,wraplength=320).pack(anchor='w')
        t=tk.Text(row,height=height,width=35,font=('Consolas',10),wrap='word',undo=True);t.pack(fill='x');self.texts[key]=t
    def add_text_tab(self,label):
        f=ttk.Frame(self.nb);self.nb.add(f,text=label);t=tk.Text(f,wrap='word',font=('Consolas',11),padx=10,pady=10);sc=ttk.Scrollbar(f,command=t.yview);t.configure(yscrollcommand=sc.set);sc.pack(side='right',fill='y');t.pack(fill='both',expand=True);return t
    def set_config(self,cfg):
        self.config_data=copy.deepcopy(cfg)
        for key,(v,kind) in self.vars.items():
            value=cfg['conditions'][key.split('.')[1]] if key.startswith('conditions.') else cfg.get(key)
            v.set(value if kind=='bool' else '' if value is None else str(value))
        for k,t in self.texts.items():t.delete('1.0','end');t.insert('1.0',cfg.get(k,''))
    def get_config(self):
        cfg=copy.deepcopy(self.config_data)
        for key,(v,kind) in self.vars.items():
            x=v.get()
            try:
                if kind in ('int','optional_int'):x=None if kind.startswith('optional') and not str(x).strip() else int(x)
                elif kind in ('float','optional_float'):x=None if kind.startswith('optional') and not str(x).strip() else float(x)
            except ValueError:raise ValueError(f'{key} 不是有效数值。')
            if key.startswith('conditions.'):cfg['conditions'][key.split('.')[1]]=x
            else:cfg[key]=x
        for k,t in self.texts.items():cfg[k]=t.get('1.0','end').strip()
        return cfg
    def selected(self):
        if not self.result or not self.tree.selection():return None
        return next(r for r in self.result['candidates'] if r['name']==self.tree.selection()[0])
    def launch_worker(self,fn,kind):
        if self.busy:return
        self.busy=True;self.analyze_btn.state(['disabled']);self.melt_btn.state(['disabled'])
        def work():
            try:self.q.put((kind,fn()))
            except Exception:self.q.put(('error',traceback.format_exc()))
        threading.Thread(target=work,daemon=True).start()
    def run(self):
        try:cfg=self.get_config()
        except Exception as e:messagebox.showerror('输入错误',str(e));return
        self.status.set('计算中；请勿把设计图当作预测结果。')
        self.launch_worker(lambda:analyze(cfg,lambda i,n,name:self.q.put(('progress',f'{i}/{n} · {name}'))),'result')
    def poll(self):
        try:
            while True:
                kind,val=self.q.get_nowait()
                if kind=='progress':self.status.set(val);continue
                self.busy=False;self.analyze_btn.state(['!disabled']);self.melt_btn.state(['!disabled'])
                if kind=='error':
                    Path('last_error.log').write_text(val,encoding='utf-8');self.status.set('失败；日志last_error.log');messagebox.showerror('计算未完成',val[-2500:])
                elif kind=='result':self.show_result(val)
                elif kind=='melt':
                    name,m=val;self.melting[name]=m;self.status.set('温度扫描完成；定义见曲线页');self.plot(m,'melt');self.nb.select(self.plot_host)
        except queue.Empty:pass
        self.after(100,self.poll)
    def show_result(self,r):
        self.result=r;self.melting={};self.tree.delete(*self.tree.get_children())
        for row in summary_rows(r):
            vals=[row.get(k) for k in self.tree['columns']]
            self.tree.insert('','end',iid=row['Candidate'],values=['NA' if v is None else f'{v:.4g}' if isinstance(v,float) else v for v in vals])
        first=r['candidates'][min(1,len(r['candidates'])-1)]['name'];self.tree.selection_set(first);self.tree.focus(first)
        n=sum(x['thermo'] is not None for x in r['candidates']);self.status.set(f'{len(r["candidates"])}候选；实际引擎成功{n}条。导出使用本次配置快照。');self.select()
    def select(self):
        r=self.selected()
        if not r:return
        self.draw();self.altext.delete('1.0','end')
        self.altext.insert('end','AB设计对齐（不是能量比对，也不是MFE预测）\n');self.insert_alignment(r['alignment'])
        self.altext.insert('end','\nB 5′→3′: '+r['sequence_B_5to3']+'\n')
        for g in r['guides'][:4]:
            self.altext.insert('end','\nGuide–Activator / '+g['profile']+'\n');self.insert_alignment(g['alignment']);self.altext.insert('end','Guide 5′→3′: '+g['guide_5to3']+'\n')
        if r['guide_error']:self.altext.insert('end','\nCas未生成：'+r['guide_error'])
        self.detail.delete('1.0','end');d={k:v for k,v in r.items() if k not in ('alignment','guides','predicted','designed','thermo')};d['designed_motifs']=r['designed']['motifs']
        if r['predicted']:d['predicted_motifs']=r['predicted']['motifs']
        if r['thermo']:d['thermo']={k:v for k,v in r['thermo'].items() if k!='pair_probabilities'}
        self.detail.insert('1.0',json.dumps(d,ensure_ascii=False,indent=2))
        self.pair_text.delete('1.0','end')
        if r['thermo']:
            self.pair_text.insert('end',r['thermo']['pair_probability_scope']+'\n\n位置是A+B拼接1起始，A长度='+str(len(self.result['config']['a_sequence']))+'\n')
            for p in sorted(r['thermo']['pair_probabilities'],key=lambda x:-x['probability'])[:1000]:self.pair_text.insert('end',f"{p['i']:4d} — {p['j']:4d}   {p['probability']:.6f}\n")
        else:self.pair_text.insert('end','未运行适用的真实引擎：配对概率为NA。')
        if r['release'] and r['release'].get('time_rows'):self.plot(r['release'],'time')
    def insert_alignment(self,al):
        for key,prefix,suffix in [('a','A 5′ ',' 3′'),('marks','     ',''),('b','B 3′ ',' 5′')]:
            self.altext.insert('end',prefix)
            for c in al['columns']:
                k=c['kind'];text=('|' if k=='WC' else ':' if k=='GU' else '×' if k=='mismatch' else ' ') if key=='marks' else c[key]
                self.altext.insert('end',text,'wc' if k=='WC' else 'gu' if k=='GU' else 'bad')
            self.altext.insert('end',suffix+'\n')
        if al.get('ambiguous'):self.altext.insert('end','存在同分对齐，不是唯一结构。\n')
    def current_structure(self):
        r=self.selected()
        if not r:return None
        mode=self.view.get();cfg=self.result['config']
        if mode=='设计结构':return r['designed']
        if mode=='预测AB':return r['predicted']
        if not r['thermo']:return None
        key={'单体A':'A','单体B':'B','AA二聚体':'AA','BB二聚体':'BB'}[mode]
        ss=r['thermo']['monomers' if len(key)==1 else 'complexes'].get(key,{}).get('structure')
        if not ss:return None
        seqs=[cfg['a_sequence'] if c=='A' else r['sequence_B_5to3'] for c in key];mats=[cfg['a_material'] if c=='A' else cfg['b_material'] for c in key]
        return analyze_structure(seqs,mats,ss,'PREDICTED_'+key+'_MFE_NOT_EXPERIMENT')
    def draw(self):
        if not hasattr(self,'canvas'):return
        self.canvas.delete('all');s=self.current_structure()
        if not s:
            self.canvas.create_text(20,35,text='无可显示的预测结构。请检查“数值 / 条件 / 状态”。\n设计视图不需要引擎；预测视图需要实际计算成功。',anchor='nw',font=('TkDefaultFont',12));return
        w=max(700,self.canvas.winfo_width());h=max(380,self.canvas.winfo_height());g=geometry(s,w,h)
        self.canvas.create_text(15,15,anchor='nw',text=s['origin'],font=('TkDefaultFont',10),fill='#37546a')
        for p,q in g['backbones']:self.canvas.create_line(*p,*q,fill='#c4cdd5',width=1.4)
        for l in g['links']:
            p,q=l['p1'],l['p2'];col=ORANGE if l['kind']=='GU' else '#88a8ba'
            if l['inter']:self.canvas.create_line(*p,*q,fill=col,dash=(3,3))
            else:self.canvas.create_line(*p,(p[0]+q[0])/2,(p[1]+q[1])/2-35,*q,smooth=True,fill=col)
        for n in g['nodes']:
            x,y=n['x'],n['y'];self.canvas.create_oval(x-8,y-8,x+8,y+8,fill='white',outline='')
            self.canvas.create_text(x,y,text=n['base'],fill=n['color'],font=('Consolas',12,'bold'))
            if n['color'] in (RED,ORANGE):self.canvas.create_line(x-4,y+8,x+4,y+8,fill=n['color'])
            length=sum(z['chain']==n['chain'] for z in g['nodes'])
            if n['local'] in (1,length) or n['local']%5==0:
                text=f"{n['chain']}:{n['local']}"+(' 5′' if n['local']==1 else ' 3′' if n['local']==length else '')
                self.canvas.create_text(x,y+22,text=text,fill=GREY,font=('TkDefaultFont',8))
        self.canvas.create_text(12,h-15,anchor='sw',text='蓝:WC · 橙:RNA G–U · 红:内部未配对/错配 · 灰:外部 | 二维拓扑，不是3D',font=('TkDefaultFont',9))
    def plot(self,data,kind):
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        for w in self.plot_host.winfo_children():w.destroy()
        fig=Figure(figsize=(7,4),dpi=100);ax=fig.add_subplot(111)
        if kind=='melt':
            rows=data['rows'];ax.plot([x['temperature_C'] for x in rows],[x['AB_fraction_of_limiting_strand'] for x in rows]);ax.axhline(.5,ls='--');ax.set_xlabel('Temperature (C)');ax.set_ylabel('AB / min(A_total, B_total)');ax.set_title('MODEL melting curve | T_half='+str(data['apparent_T_half_C']))
        else:
            rows=data['time_rows'];ax.plot([x['time_s'] for x in rows],[x['net_release_pct_of_AB0'] for x in rows]);ax.set_xlabel('Time (s)');ax.set_ylabel('Net release / initial AB (%)');ax.set_title('CONDITIONAL 1:1 model; user-supplied rates')
        fig.tight_layout();self.plot_canvas=FigureCanvasTkAgg(fig,master=self.plot_host);self.plot_canvas.draw();self.plot_canvas.get_tk_widget().pack(fill='both',expand=True)
    def melt(self):
        r=self.selected()
        if not r:return
        name=r['name'];self.status.set('温度扫描中；使用成功计算的参数快照。')
        self.launch_worker(lambda:(name,scan_selected(self.result,name)),'melt')
    def load(self):
        p=filedialog.askopenfilename(filetypes=[('JSON','*.json')])
        if p:
            try:self.set_config(load_config(json.loads(Path(p).read_text(encoding='utf-8'))));self.status.set('配置已载入，点击生成以更新结果。')
            except Exception as e:messagebox.showerror('无法载入',str(e))
    def save(self):
        try:cfg=self.get_config();p=filedialog.asksaveasfilename(defaultextension='.json',initialfile='config_v04.json')
        except Exception as e:messagebox.showerror('输入错误',str(e));return
        if p:Path(p).write_text(json.dumps(cfg,ensure_ascii=False,indent=2),encoding='utf-8')
    def export(self):
        if not self.result:messagebox.showinfo('提示','先生成结果。');return
        p=filedialog.asksaveasfilename(defaultextension='.zip',initialfile='AptCas_v04_MODEL_RESULTS.zip')
        if p:Path(p).write_bytes(result_zip(self.result,self.melting));self.status.set('已导出上次成功计算的配置与结果。')
    def open_report(self):
        if not self.result:return
        p=Path(tempfile.mkdtemp(prefix='aptcas_'))/'report.html';p.write_text(report_html(self.result),encoding='utf-8');webbrowser.open(p.as_uri())
    def save_svg(self):
        s=self.current_structure()
        if not s:return
        p=filedialog.asksaveasfilename(defaultextension='.svg',initialfile='structure_MODEL.svg')
        if p:Path(p).write_text(svg_structure(s,self.view.get()),encoding='utf-8')
    def copy_b(self):
        r=self.selected()
        if r:self.clipboard_clear();self.clipboard_append(r['sequence_B_5to3']);self.status.set('已复制B 5′→3′序列。')
    def open_small(self):
        from small_molecule_lab import SmallMoleculeWindow
        if getattr(self,"small_window",None) is not None and self.small_window.winfo_exists():self.small_window.lift();return self.small_window
        self.small_window=SmallMoleculeWindow(self);return self.small_window
    def check_engine(self):messagebox.showinfo('引擎状态',json.dumps(capabilities(),ensure_ascii=False,indent=2)+'\n\n无引擎时不能计算能量。见README安装说明。')
    def load_demo(self):
        c=default_config();what=self.demo.get()
        if what=='RNA':
            c['a_material']=c['b_material']='RNA';c['a_sequence']=c['a_sequence'].replace('T','U');c['edits']='\n'.join(line.split('|',1)[0]+'|'+line.split('|',1)[1].replace('T','U') for line in c['edits'].splitlines() if line.strip());c['binding_length']=28;c['a_start1']=2
            c['cas_profile']='LwaCas13a';c['spacer_length']=28;c['activator_type']='ssRNA';c['reporter']='ssRNA'
        elif what=='mixed':c['a_material']='RNA';c['a_sequence']=c['a_sequence'].replace('T','U');c['backend']='nupack'
        self.set_config(c);self.status.set('演示为任意序列；尚未运行。')
    def cas_defaults(self):
        from aptcas.cas import PROFILES
        p=PROFILES[self.vars['cas_profile'][0].get()];self.vars['spacer_length'][0].set(p['length']);self.vars['reporter'][0].set(p['reporter']);self.status.set('已设置长度/reporter；未改动材料或Activator。')
    def scan_dialog(self):
        try:
            c=self.get_config();a=clean_sequence(c['a_sequence'],c['a_material']);ref=revcomp(a[c['a_start1']-1:c['a_start1']-1+c['binding_length']],c['b_material'])
            st=simpledialog.askstring('位点扫描','输入：类型,位置列表,长度或插入序列\n例如 sub,5 10 15\n或 ins,8 12,TT\n或 del,8 12,2',initialvalue='ins,8 12,TT')
            if not st:return
            x=st.split(',');kind=x[0].strip();pos=[int(z) for z in x[1].split()]
            text=scan_edits(ref,pos,kind,int(x[2]) if kind=='del' and len(x)>2 else 1,x[2].strip() if kind=='ins' and len(x)>2 else 'T',c['b_material'])
            self.texts['edits'].delete('1.0','end');self.texts['edits'].insert('1.0',text)
        except Exception as e:messagebox.showerror('扫描输入错误',str(e))
    def edit_structure(self):
        r=self.selected()
        if not r:messagebox.showinfo('提示','先生成候选，再指定结构。');return
        db=simpledialog.askstring('指定结构','两条链用&分隔；只支持非假结 .()\n这会更改设计假设，不会强制MFE预测服从它。',initialvalue=r['designed']['db'])
        if db is None:return
        try:
            cfg=self.get_config();analyze_structure([cfg['a_sequence'],r['sequence_B_5to3']],[cfg['a_material'],cfg['b_material']],db)
            self.config_data.setdefault('specified_structures',{})[r['name']]=db;self.status.set('已更新指定结构；点击生成后生效。')
        except Exception as e:messagebox.showerror('结构错误',str(e))
    def json_editor(self):
        win=tk.Toplevel(self);win.title('完整配置（修改后应用，随后点击生成）');win.geometry('800x720')
        t=tk.Text(win,font=('Consolas',10),undo=True);t.pack(fill='both',expand=True);t.insert('1.0',json.dumps(self.get_config(),ensure_ascii=False,indent=2))
        def apply():
            try:self.set_config(load_config(json.loads(t.get('1.0','end'))));win.destroy()
            except Exception as e:messagebox.showerror('配置错误',str(e))
        ttk.Button(win,text='应用配置',command=apply).pack()

if __name__=='__main__':App().mainloop()
