# -*- coding: utf-8 -*-
"""Tk desktop workbench, integrated into AptCas 0.5. No network, no automatic installer."""
import copy, json, queue, threading, traceback, tkinter as tk
from pathlib import Path
from tkinter import ttk, messagebox, filedialog, simpledialog
from aptcas.small_molecule import defaults, validate, screen, ATP_27, SYNTHETIC_47, sensitivity, salt_scan, selected_melt
from aptcas.small_export import bundle, draw_curve, summary, fmt
from aptcas.engines import capabilities
from aptcas.structure import analyze_structure
from aptcas.visual import geometry, RED, ORANGE, GREY
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg

COLS=[('candidate','候选 ID',127),('core_length','互补区 nt',64),('blocker_length','总 nt',56),('mismatch_count','错配',52),
      ('local_Tm_C','局部 Tm °C',90),('local_DeltaG_ref_kcal_mol','ΔG 参考',88),('KdB_nM','KdB nM',90),
      ('blank_pct','背景 %',72),('focus_total_pct','总释放 %',82),('focus_net_pp','净增量 pp',86),('passes_model_filter','筛选',68),('guide_windows','Guide窗口',90)]

class SmallMoleculeWindow(tk.Toplevel):
    def __init__(self,parent):
        super().__init__(parent);self.parent=parent;self.title('AptCas Design Lab 0.5 | 小分子适配体 / Blocker筛选');self.geometry(f'{min(1480,self.winfo_screenwidth()-40)}x{min(920,self.winfo_screenheight()-80)}+10+10');self.minsize(1060,680)
        self.cfg=defaults();self.result=None;self.salt={};self.melts={};self.vars={};self.texts={};self.busy=False;self.q=queue.Queue();self.current_sort={};self.closed=False
        self.protocol('WM_DELETE_WINDOW',self.close);self.build();self.set_config(self.cfg);self.after(100,self.poll)
    def close(self):
        self.closed=True;self.destroy()
    def page(self,nb,title):
        outer=ttk.Frame(nb);nb.add(outer,text=title);can=tk.Canvas(outer,highlightthickness=0,width=385);sb=ttk.Scrollbar(outer,orient='vertical',command=can.yview);can.configure(yscrollcommand=sb.set);sb.pack(side='right',fill='y');can.pack(fill='both',expand=True)
        f=ttk.Frame(can,padding=9);wid=can.create_window((0,0),window=f,anchor='nw');f.bind('<Configure>',lambda e:can.configure(scrollregion=can.bbox('all')));can.bind('<Configure>',lambda e:can.itemconfigure(wid,width=e.width));return f
    def field(self,f,label,k,kind='float',options=None):
        fr=ttk.Frame(f,padding=(0,3));fr.pack(fill='x');ttk.Label(fr,text=label,wraplength=350).pack(anchor='w');v=tk.StringVar();self.vars[k]=(v,kind)
        if options:ttk.Combobox(fr,values=options,textvariable=v,state='readonly').pack(fill='x')
        else:ttk.Entry(fr,textvariable=v).pack(fill='x')
    def text(self,f,label,k,height=3):
        ttk.Label(f,text=label).pack(anchor='w',pady=(7,2));t=tk.Text(f,height=height,font=('Consolas',11),wrap='word');t.pack(fill='x');self.texts[k]=t
    def note(self,f,s):ttk.Label(f,text=s,wraplength=350,foreground='#526577',justify='left').pack(fill='x',pady=7)
    def build(self):
        head=ttk.Frame(self,padding=(12,10,12,7));head.pack(fill='x');ttk.Label(head,text='AptCas 0.5  |  小分子适配体工作区',font=('TkDefaultFont',17,'bold')).pack(side='left');ttk.Label(head,text='  MODEL ONLY · 非实验数据',foreground='#a55a2d').pack(side='left')
        util=ttk.Frame(self,padding=(12,0,12,5));util.pack(fill='x')
        for text,fn in [('导出补充材料 ZIP',self.export),('保存配置',self.save),('载入配置',self.load),('引擎状态',self.engines)]:ttk.Button(util,text=text,command=fn).pack(side='left',padx=2)
        bar=ttk.Frame(self,padding=(12,0,12,8));bar.pack(fill='x');self.runbtn=ttk.Button(bar,text='① 批量筛选 Blocker',command=self.run);self.runbtn.pack(side='left')
        ttk.Button(bar,text='② 选中候选盐扫描',command=self.scan_salt).pack(side='left',padx=4);ttk.Button(bar,text='③ 选中候选温度扫描',command=self.scan_melt).pack(side='left')
        ttk.Button(bar,text='输入选中候选 KdB',command=self.user_kd).pack(side='left',padx=4);ttk.Button(bar,text='复制 Blocker',command=self.copy_blocker).pack(side='left');ttk.Button(bar,text='送入原结构编辑器',command=self.transfer).pack(side='left',padx=4)
        self.status=tk.StringVar(value='先确认构建体和条件。默认运行局部参考模型；全结构引擎需另装。');ttk.Label(self,textvariable=self.status,anchor='w',padding=(12,0)).pack(fill='x')
        pane=ttk.Panedwindow(self,orient='horizontal');pane.pack(fill='both',expand=True,padx=10,pady=7);left=ttk.Frame(pane,width=400);right=ttk.Frame(pane);pane.add(left,weight=0);pane.add(right,weight=1)
        nb=ttk.Notebook(left);nb.pack(fill='both',expand=True);f=self.page(nb,'序列 / 扫描');g=self.page(nb,'条件 / 模型');h=self.page(nb,'靶标 / SOP');j=self.page(nb,'高级 / 导出')
        r=ttk.Frame(f);r.pack(fill='x');ttk.Button(r,text='ATP 27 nt',command=lambda:self.preset(False)).pack(side='left');ttk.Button(r,text='Synthetic 47 nt',command=lambda:self.preset(True)).pack(side='left',padx=6)
        self.text(f,'Aptamer DNA (5′→3′)','aptamer',4)
        for label,k in [('窗口起点下限（1起始）','start_min'),('窗口起点上限（0=全长）','start_max'),('最短互补区 nt','length_min'),('最长互补区 nt','length_max'),('最多错配（0–2）','max_mismatches')]:self.field(f,label,k,'int')
        self.field(f,'错配位点（B互补区5′坐标；-1末端；空=全部）','mismatch_positions','str')
        self.field(f,'5′延长序列（自行提供，可空）','extension_5','str');self.field(f,'3′延长序列（自行提供，可空）','extension_3','str');self.field(f,'Lba Cas12a spacer 长度（18–24）','spacer_length','int')
        self.note(f,'8–14 nt核心通常不足以产生完整Cas12a识别窗口。程序不擅自生成尾巴。可输入候选尾序列或比较更长窗口；延长区的暴露不等于真实Cas激活风险。')
        self.field(g,'计算方式（明确选择）','backend','str',['local_nn_reference','vienna','none'])
        for lab,k in [('温度 °C','celsius'),('NaCl mM（识别阶段外加）','na_mM'),('KCl mM','k_mM'),('MgCl₂ mM','mg_mM'),('Aptamer总浓度 nM','a_nM'),('Blocker总浓度 nM','b_nM'),('空白游离B上限 %','max_blank_pct'),('关注浓度净增量下限 pp','min_net_pp'),('总释放目标 %（只评估可行性）','goal_total_pct')]:self.field(g,lab,k)
        self.note(g,'local_nn_reference：局部Tm采用NN模型及Mg校正；ΔG/Kd为Mg=0单价盐参考，不含折叠、延长区效应。错配Kd无参数时为NA。NUPACK/Vienna必须真正计算成功才显示全结构；不会静默降级。')
        self.field(h,'靶标名称','target_name','str');self.field(h,'靶标剂量与Kd共用单位','target_unit','str',['pM','nM','uM','mM','M']);self.field(h,'靶标Kd（同单位；常数不随加样稀释）','target_kd');self.field(h,'关注输入浓度（筛选）','focus_dose');self.field(h,'输入浓度列表（含0，逗号分隔）','target_doses','list');self.field(h,'样本体积 μL','sample_uL');self.field(h,'识别阶段总 μL','recognition_uL');self.field(h,'Cas阶段总 μL','cas_uL');self.note(h,'所有靶标浓度为输入样本口径。程序自动换算识别与Cas阶段的名义浓度。平衡置换计算只针对识别阶段，不把Cas捕获或孵育时间当成平衡证明。')
        self.field(j,'NaCl扫描列表 mM（选中候选）','salt_sweep_mM','list');self.field(j,'靶标Kd敏感性列表（同靶标单位）','target_kd_sensitivity','list');self.field(j,'候选总数上限','max_generated','int');self.field(j,'完整引擎调用数上限','max_engine_jobs','int');self.field(j,'导出矢量图前N候选','export_top','int');self.text(j,'靶标Kd文献 / 假设说明','target_kd_note',4)
        ttk.Button(j,text='编辑完整JSON（含逐候选Kd表）',command=self.edit_json).pack(fill='x',pady=7);self.note(j,'全部候选与剂量点导出；矢量图和Kd敏感性导出前N个及选中候选。盐/温度扫描需先点击计算。原始参数、序列、引擎状态和模型限制随ZIP保存。')
        table=ttk.Frame(right);table.pack(fill='x');self.tree=ttk.Treeview(table,columns=[x[0] for x in COLS],show='headings',height=9,selectmode='browse');
        for key,label,width in COLS:self.tree.heading(key,text=label,command=lambda k=key:self.sort(k));self.tree.column(key,width=width,anchor='center',stretch=False)
        sy=ttk.Scrollbar(table,orient='vertical',command=self.tree.yview);sx=ttk.Scrollbar(table,orient='horizontal',command=self.tree.xview);self.tree.configure(yscrollcommand=sy.set,xscrollcommand=sx.set);sy.pack(side='right',fill='y');sx.pack(side='bottom',fill='x');self.tree.pack(fill='x');self.tree.bind('<<TreeviewSelect>>',lambda e:self.select())
        self.nb=ttk.Notebook(right);self.nb.pack(fill='both',expand=True,pady=(7,0));pf=ttk.Frame(self.nb);self.nb.add(pf,text='置换剂量曲线');self.fig=Figure(figsize=(7,4.5),dpi=100);self.ax=self.fig.add_subplot(111);self.plotcanvas=FigureCanvasTkAgg(self.fig,master=pf);self.plotcanvas.get_tk_widget().pack(fill='both',expand=True)
        sf=ttk.Frame(self.nb);self.nb.add(sf,text='核酸结构 / 配对');tb=ttk.Frame(sf);tb.pack(fill='x');self.view=tk.StringVar(value='设计双链');box=ttk.Combobox(tb,textvariable=self.view,state='readonly',values=['设计双链','预测双链','适配体MFE','Blocker MFE'],width=18);box.pack(side='left');box.bind('<<ComboboxSelected>>',lambda e:self.draw_structure());self.canvas=tk.Canvas(sf,bg='white',highlightthickness=0);self.canvas.pack(fill='both',expand=True);self.canvas.bind('<Configure>',lambda e:self.draw_structure())
        self.details=self.texttab('数值 / crRNA / 状态');self.scantext=self.texttab('盐 / 温度扫描');self.helptext=self.texttab('操作说明');self.helptext.insert('1.0','1. 选择ATP或人工测试序列。2. 设置扫描窗口、浓度和参考/真实引擎。3. 点击①，选候选查看释放曲线、结构和guide。\n\n默认局部NN参考模型可在基本依赖下直接运行；它不等价于完整适配体结构。要做ViennaRNA计算，应缩小窗口或提高引擎调用上限。无Kd时NA不是0。\n\n背景释放%=100×Bfree(0)/Btotal；总释放%=100×Bfree(L)/Btotal；净增量pp=两者之差；净置换%=100×(Bfree(L)−Bfree(0))/AB(0)。有限靶标质量守恒；无Cas动力学。\n\n每种候选可输入明确标注的实测或假设KdB，必须记录来源。盐扫描不会将该Kd自动外推到其他盐条件。\n\n导出补充材料为可复算的模型文件，不是实验结果，也不是最终订购单。')
    def texttab(self,title):
        f=ttk.Frame(self.nb);self.nb.add(f,text=title);t=tk.Text(f,wrap='word',font=('Consolas',10));s=ttk.Scrollbar(f,orient='vertical',command=t.yview);t.configure(yscrollcommand=s.set);s.pack(side='right',fill='y');t.pack(fill='both',expand=True);return t
    def preset(self,extended):
        c=defaults();c['aptamer']=SYNTHETIC_47 if extended else ATP_27;c['title']='Synthetic 47 nt' if extended else 'ATP 27 nt';
        if extended:c.update(target_name='Hypothetical ligand',target_kd_note='Hypothetical test fixture only')
        self.set_config(c);self.status.set('已载入预设，未重新计算。')
    def set_config(self,c):
        self.cfg=copy.deepcopy(c)
        for k,(v,kind) in self.vars.items():v.set(', '.join(str(x) for x in c[k]) if kind=='list' else str(c[k]))
        for k,t in self.texts.items():t.delete('1.0','end');t.insert('1.0',c[k])
    def get_config(self):
        c=copy.deepcopy(self.cfg)
        for k,(v,kind) in self.vars.items():
            x=v.get().strip();c[k]=int(x) if kind=='int' else float(x) if kind=='float' else x
        for k,t in self.texts.items():c[k]=t.get('1.0','end').strip()
        return validate(c)
    def worker(self,fn,kind):
        if self.busy:messagebox.showinfo('提示','已有任务运行中。',parent=self);return
        self.busy=True;self.runbtn.state(['disabled']);self.status.set('计算中…')
        def work():
            try:self.q.put((kind,fn()))
            except Exception:self.q.put(('error',traceback.format_exc()))
        threading.Thread(target=work,daemon=True).start()
    def run(self):
        try:c=self.get_config()
        except Exception as e:messagebox.showerror('参数错误',str(e),parent=self);return
        self.worker(lambda:screen(c,lambda i,n,name:self.q.put(('progress',f'{i}/{n} · {name}'))),'result')
    def poll(self):
        if self.closed:return
        try:
            while True:
                k,v=self.q.get_nowait()
                if k=='progress':self.status.set(v);continue
                self.busy=False;self.runbtn.state(['!disabled'])
                if k=='error':self.status.set('计算失败，未生成新结果。');messagebox.showerror('计算错误',v[-1800:],parent=self)
                elif k=='result':self.show_result(v)
                elif k in ('salt','melt'):
                    name,data=v;(self.salt if k=='salt' else self.melts)[name]=data;self.scantext.delete('1.0','end');self.scantext.insert('1.0',json.dumps(data,ensure_ascii=False,indent=2));self.nb.select(self.scantext.master);self.status.set('扫描完成（模型）；可随ZIP导出。')
                elif k=='export':self.status.set('已导出：'+v)
        except queue.Empty:pass
        self.after(100,self.poll)
    def show_result(self,r):
        self.result=r;self.salt={};self.melts={};self.rows={x['candidate']:x for x in summary(r)};self.lookup={x['candidate']:x for x in r['candidates']};self.tree.delete(*self.tree.get_children())
        for row in self.rows.values():self.tree.insert('','end',iid=row['candidate'],values=[fmt(row.get(k)) for k,_,_ in COLS])
        first=r['candidates'][0]['candidate'];self.tree.selection_set(first);self.tree.focus(first);self.select()
        n=len(self.rows);ok=sum(x['passes_model_filter'] is True for x in r['candidates']);ng=sum(bool(x['guides']) for x in r['candidates']);self.status.set(f'{n}候选；模型筛选通过 {ok}；完整guide窗口 {ng}条。空白约束下模型总释放上限 {fmt(r["feasibility"]["max_focus_total_pct"])}%；非实验结果。')
    def sort(self,k):
        if not self.result:return
        reverse=not self.current_sort.get(k,False);self.current_sort[k]=reverse
        names=list(self.tree.get_children());present=[n for n in names if self.rows[n].get(k) is not None];missing=[n for n in names if self.rows[n].get(k) is None];present.sort(key=lambda n:self.rows[n][k],reverse=reverse)
        for i,n in enumerate(present+missing):self.tree.move(n,'',i)
    def selected(self):return self.lookup[self.tree.selection()[0]] if self.result and self.tree.selection() else None
    def select(self):
        r=self.selected()
        if not r:return
        c=self.result['config'];draw_curve(self.ax,r,c);self.fig.subplots_adjust(left=.14,right=.90,bottom=.18,top=.89);self.plotcanvas.draw_idle();self.draw_structure()
        self.details.delete('1.0','end');self.details.insert('1.0','竞争模型可行性（与具体序列独立）\n'+json.dumps(self.result['feasibility'],ensure_ascii=False,indent=2)+'\n\n计算条件与结果（非实验数据）\n'+json.dumps(self.rows[r['candidate']],ensure_ascii=False,indent=2)+'\n\nGuide窗口列表（仅序列配对）\n'+json.dumps([{k:v for k,v in g.items() if k!='alignment'} for g in r['guides']],ensure_ascii=False,indent=2)+'\n\n剂量点\n'+json.dumps(r['curve'],ensure_ascii=False,indent=2))
    def draw_structure(self):
        if not hasattr(self,'canvas'):return
        self.canvas.delete('all');r=self.selected()
        if not r:return
        c=self.result['config'];mode=self.view.get();ss=r['designed_db'] if mode=='设计双链' else r['predicted_db'] if mode=='预测双链' else r['aptamer_mfe_db'] if mode=='适配体MFE' else r['blocker_mfe_db']
        if not ss:self.canvas.create_text(20,30,anchor='nw',text='NA：没有实际结构引擎结果。\n请选择设计双链，或先安装并运行适用的结构引擎。',fill='#526577');return
        seqs=[c['aptamer'],r['blocker']] if mode in ('设计双链','预测双链') else [c['aptamer']] if mode=='适配体MFE' else [r['blocker']]
        st=analyze_structure(seqs,['DNA']*len(seqs),ss,'DESIGNED_NOT_PREDICTION' if mode=='设计双链' else 'PREDICTED_MFE_NOT_EXPERIMENT')
        w=max(750,self.canvas.winfo_width());hh=max(420,self.canvas.winfo_height());g=geometry(st,w,hh);self.canvas.create_text(15,15,anchor='nw',text=st['origin'],fill='#526577')
        for p,q in g['backbones']:self.canvas.create_line(*p,*q,fill='#bbc8d0',width=1.4)
        for link in g['links']:
            p,q=link['p1'],link['p2'];self.canvas.create_line(*p,*q,fill='#83a4b8',dash=(3,3) if link['inter'] else ())
        for node in g['nodes']:
            x,y=node['x'],node['y'];self.canvas.create_oval(x-8,y-8,x+8,y+8,fill='white',outline='');self.canvas.create_text(x,y,text=node['base'],fill=node['color'],font=('Consolas',12,'bold'))
            if node['color'] in (RED,ORANGE):self.canvas.create_line(x-4,y+8,x+4,y+8,fill=node['color'])
            if node['local']==1 or node['local']%5==0:self.canvas.create_text(x,y+23,text=node['label'],fill=GREY,font=('TkDefaultFont',8))
    def scan_salt(self):
        r=self.selected()
        if r:
            result=self.result;name=r['candidate'];self.worker(lambda:(name,salt_scan(result,name)),'salt')
    def scan_melt(self):
        r=self.selected()
        if r:
            result=self.result;name=r['candidate'];self.worker(lambda:(name,selected_melt(result,name)),'melt')
    def copy_blocker(self):
        r=self.selected()
        if r:self.clipboard_clear();self.clipboard_append(r['blocker']);self.status.set('已复制候选Blocker，未实验验证。')
    def user_kd(self):
        r=self.selected()
        if not r:return
        kb=simpledialog.askfloat('逐候选 KdB','输入 KdB (nM)，实测或明确假设；仅用于本候选。',parent=self,minvalue=1e-12)
        if kb is None:return
        source=simpledialog.askstring('Kd来源','注明实测/假设及温度、缓冲条件：',parent=self)
        if not source:return
        try:c=self.get_config()
        except Exception as e:messagebox.showerror('参数错误',str(e),parent=self);return
        old=self.result['config']
        if any(c[k]!=old[k] for k in ('aptamer','extension_5','extension_3','na_mM','k_mM','mg_mM','celsius','a_nM','b_nM')):
            messagebox.showerror('条件已改变','请先重新筛选，再输入当前候选的Kd。',parent=self);return
        c['measured_kdb_rows']=[x for x in c['measured_kdb_rows'] if x['candidate']!=r['candidate']]+[dict(candidate=r['candidate'],aptamer=c['aptamer'],blocker=r['blocker'],KdB_nM=kb,source=source,conditions={k:c[k] for k in ('na_mM','k_mM','mg_mM','celsius')})]
        self.set_config(c);self.run()
    def transfer(self):
        r=self.selected()
        if not r:return
        if not hasattr(self.parent,'set_config') or not hasattr(self.parent,'config_data'):messagebox.showinfo('提示','请在原AptCas主程序内打开本工作区后使用。',parent=self);return
        if getattr(self.parent,'busy',False):messagebox.showinfo('提示','原结构编辑器正在计算。',parent=self);return
        from aptcas.workflow import default_config
        c=self.result['config'];g=default_config();g.update(title='SMALL MOLECULE candidate '+r['candidate'],a_sequence=c['aptamer'],b_sequence=r['blocker'],a_start1=r['start1'],binding_length=r['core_length'],edits='',backend=c['backend'] if c['backend'] in ('nupack','vienna') else 'none',spacer_length=c['spacer_length'],specified_structures={'REF' if r['blocker']==r['core_B'] and r['mismatch_count']==0 else 'INPUT':r['designed_db']})
        g['conditions'].update(celsius=c['celsius'],sodium_M=(c['na_mM']+c['k_mM'])/1000,magnesium_M=c['mg_mM']/1000,a_nM=c['a_nM'],b_nM=c['b_nM']);g['activator_start1']=r['guides'][0]['coordinate_1'] if r['guides'] else 1
        self.parent.set_config(g);self.parent.status.set('已导入小分子候选；请在主窗口点击生成。');self.parent.lift();self.status.set('已导入主窗口，保留原有编辑和结构分析功能。')
    def engines(self):messagebox.showinfo('引擎状态',json.dumps(capabilities(),ensure_ascii=False,indent=2)+'\n\n局部NN可使用Biopython，无需额外结构引擎。',parent=self)
    def save(self):
        try:c=self.get_config();p=filedialog.asksaveasfilename(parent=self,defaultextension='.json',initialfile='PublicExample_small_config_v05.json')
        except Exception as e:messagebox.showerror('参数错误',str(e),parent=self);return
        if p:Path(p).write_text(json.dumps(c,ensure_ascii=False,indent=2),encoding='utf-8')
    def load(self):
        p=filedialog.askopenfilename(parent=self,filetypes=[('JSON','*.json')])
        if p:
            try:self.set_config(validate(json.loads(Path(p).read_text(encoding='utf-8-sig'))));self.status.set('已载入配置；点击筛选更新结果。')
            except Exception as e:messagebox.showerror('配置错误',str(e),parent=self)
    def edit_json(self):
        try:c=self.get_config()
        except Exception as e:messagebox.showerror('参数错误',str(e),parent=self);return
        w=tk.Toplevel(self);w.title('完整配置JSON');w.geometry('780x700');t=tk.Text(w,font=('Consolas',10));t.pack(fill='both',expand=True);t.insert('1.0',json.dumps(c,ensure_ascii=False,indent=2))
        def apply():
            try:self.set_config(validate(json.loads(t.get('1.0','end'))));w.destroy()
            except Exception as e:messagebox.showerror('配置错误',str(e),parent=w)
        ttk.Button(w,text='应用（随后点击筛选）',command=apply).pack()
    def export(self):
        if not self.result:return
        p=filedialog.asksaveasfilename(parent=self,defaultextension='.zip',initialfile='AptCas_v05_SmallMolecule_MODEL_RESULTS.zip')
        if not p:return
        result=self.result;sel=self.selected()['candidate'] if self.selected() else None;salt=copy.deepcopy(self.salt);melts=copy.deepcopy(self.melts)
        def run():Path(p).write_bytes(bundle(result,sel,salt,melts));return p
        self.worker(run,'export')

def main():
    root=tk.Tk();root.withdraw();w=SmallMoleculeWindow(root);w.protocol('WM_DELETE_WINDOW',root.destroy);root.mainloop()
if __name__=='__main__':main()
