# -*- coding: utf-8 -*-
"""AptCas 0.6: staged desktop workflow, offline. All calculations are conditional models."""
from __future__ import annotations
import copy, json, queue, threading, sys, subprocess, re
from pathlib import Path
from collections import Counter
import tkinter as tk
from tkinter import ttk, filedialog, messagebox, simpledialog, font as tkfont
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from aptcas import DISPLAY_VERSION
from aptcas.provenance import atomic_write
from aptcas.unified import defaults, validate, screen, enumerate_designs, migrate_v05, evaluate, selected_scans, kd_record, PROFILES
from aptcas.unified_export import bundle, draw_release, summary
from aptcas.engines import capabilities
from aptcas.structure import analyze_structure
from aptcas.visual import geometry
from aptcas.sequences import alignment_text

INK='#243746'; MUTED='#637583'; BG='#f0f4f6'; WHITE='#ffffff'; TEAL='#256b79'; PALE='#e6f0f2'; AMBER='#a2692a'; GREEN='#246a56'; RED='#a63540'
LABELS={'PASS':'通过','FAIL':'未通过','NA':'待计算','NOT_REQUIRED':'未启用','NOT_MET':'未达标','NEEDS_CALCULATION':'待计算','MODEL_CRITERIA_MET_UNVALIDATED':'模型达标·未验证'}
TYPES={'Offset':'错位互补','Reference':'完全互补','Mismatch':'单碱基错配','Double mismatch':'双错配','Multiple mismatch':'多位错配','Insertion':'B凸起设计','Terminal insertion':'末端延长','Deletion':'A凸起设计','Terminal deletion':'末端缺失','Internal loop design':'内环设计','Combined':'组合编辑','Manual':'手动编辑'}
COLS=[('candidate','候选 ID',157),('edit_type','结构类型',107),('core_length','窗口 nt',64),('blocker_length','总 nt',58),('local_Tm_C','局部Tm °C',85),('KdB_nM','KdB nM',90),('blank_pct','背景 %',76),('focus_total_pct','总释放 %',82),('focus_net_pp','净增量 pp',85),('focus_displacement_pct','净置换 %',84),('guide_windows','Guide数',63),('overall_status','综合评价',126)]
HELP=f'''AptCas Design Lab {DISPLAY_VERSION} | Unified Aptamer Design

1 项目：选择自定义DNA/RNA序列，或明确载入文献预设；必须重新核对靶标Kd和实验条件。没有Kd也可以做序列设计，置换结果为NA。
2 序列设计：先扫描完全互补参考窗口，再从结果表选中一个窗口，生成该窗口的变体。若需全窗口变体，使用“全范围变体”；超过上限会报错，不会静默截断。
3 计算条件：确认温度、盐、核酸浓度、体积和判定阈值。设置总释放目标后，低于目标的候选不会显示综合达标。
4 结果：查看四种释放指标、独立判定项、设计/预测结构、Guide和扫描。使用完整引擎或实测Kd才可对复杂变体进行亲和力计算。
5 导出：保存计算时的参数、核酸序列、编辑坐标、全部候选和剂量结果、CSV/SVG/HTML。图形导出为前N条加选中候选。

坐标：适配体窗口从5′端第1位计数。编辑位点是原参考Blocker核心5′端坐标；-1最后一位。插入为“在第p位之后”，0=5′端之前；空=内部所有间隙。缺失/替换留空为所有碱基。
自动枚举：单错配逐位尝试其他三种碱基；插入逐个间隙枚举所选长度的全部碱基组合；缺失逐位删除指定长度；内环以替换指定原片段构建，长度1–3；组合=两种不同编辑类型各一次且不冲突；错配数支持最多N个或恰好N个（含独立参考链），连续替换位点上限0=不限。组合编辑中错配组可与另一类编辑组合。保留具有不同设计坐标的相同序列，导出其来源。
内环、凸起是设计假设，不是预测结论。手动编辑每行一个：sub:5:A 或 ins:4:TT 或 del:5:1 或 replace:5:2:AGT；多操作用分号，原坐标不移动。

局部NN：仅DNA/DNA等长核心，Tm使用局部最近邻模型，ΔG和Kd为Mg=0单价盐参考；无完整折叠、尾序列影响。错配Kd及插入/缺失Kd不可用时保持NA。NUPACK/Vienna必须安装并实际运行；不静默回退。RNA/混合链使用完整引擎或用户Kd；没有引擎仍可生成和绘制设计结构。

竞争模型：1:1互斥 A+B↔AB，A+L↔AL，有限靶标质量守恒；仅识别阶段平衡，无Cas捕获/动力学/构象耦合/三元体/同源二聚体。核酸靶标若提供互斥Kd也可做简化模型，但不等于链迁移动力学；旧结构编辑器保留独立核酸入侵链平衡功能。Kd来源与条件随报告导出。

Guide：完整Blocker上逐窗配对，只作序列兼容和设计未配对区检查；不自动生成延长序列，不预测Cas活性。全模型达标仍需实验。所有图表为计算模型，不是测量数据。'''

def fmt(v):return '—' if v is None else f'{v:.4g}' if isinstance(v,float) else str(v)

def translate(k,v):return LABELS.get(v,v) if isinstance(v,str) else fmt(v)

class UnifiedApp(tk.Tk):
    def __init__(self):
        super().__init__();self.title(f'AptCas Design Lab {DISPLAY_VERSION} — Unified Aptamer Design');self.geometry(f'{min(1450,self.winfo_screenwidth()-30)}x{min(915,self.winfo_screenheight()-70)}+10+10');self.minsize(1100,700);self.configure(bg=BG)
        self.cfg=defaults();self.vars={};self.texts={};self.result=None;self.reference_result=None;self.window=None;self.selected_id=None;self.scans={};self.busy=False;self.queue=queue.Queue();self.sort_reverse={};self._loading=False
        self.build();self.set_config(self.cfg);self.after(100,self.poll)
    def build(self):
        families=set(tkfont.families(self));ui_font=next((x for x in ['Microsoft YaHei UI','Microsoft YaHei','Noto Sans CJK SC','PingFang SC'] if x in families),None)
        if ui_font:
            for name in ('TkDefaultFont','TkTextFont','TkMenuFont','TkHeadingFont','TkCaptionFont','TkSmallCaptionFont','TkTooltipFont'):
                try:tkfont.nametofont(name).configure(family=ui_font,size=10)
                except tk.TclError:pass
        sty=ttk.Style(self)
        if 'clam' in sty.theme_names():sty.theme_use('clam')
        sty.configure('.',font=('TkDefaultFont',10),foreground=INK)
        sty.configure('TFrame',background=BG);sty.configure('TLabel',background=BG,foreground=INK);sty.configure('TNotebook',background=BG,borderwidth=0);sty.configure('TNotebook.Tab',padding=(12,7));sty.map('TNotebook.Tab',background=[('selected',WHITE)],foreground=[('selected',TEAL)])
        sty.configure('TLabelframe',background=BG,borderwidth=1,relief='solid');sty.configure('TLabelframe.Label',background=BG,foreground=TEAL,font=('TkDefaultFont',10,'bold'));sty.configure('TCheckbutton',background=BG);sty.configure('TButton',padding=(9,6));sty.configure('Primary.TButton',background=TEAL,foreground='white',padding=(13,7));sty.map('Primary.TButton',background=[('active','#33818f'),('disabled','#b8c7ce')],foreground=[('disabled','#f5f5f5')]);sty.configure('Treeview',background=WHITE,fieldbackground=WHITE,rowheight=27,borderwidth=0);sty.configure('Treeview.Heading',background='#e0e9ed',padding=6,foreground=INK);sty.map('Treeview',background=[('selected','#cde5e9')],foreground=[('selected',INK)])
        head=ttk.Frame(self,padding=(18,12,18,6));head.pack(fill='x');ttk.Label(head,text=f'AptCas Design Lab {DISPLAY_VERSION}',font=('TkDefaultFont',19,'bold')).pack(side='left');ttk.Label(head,text='   通用适配体设计  /  MODEL ONLY',foreground=MUTED).pack(side='left',pady=4)
        for t,fn in [('旧版工具',self.open_legacy),('引擎状态',self.show_engines),('载入配置',self.load),('保存配置',self.save)]:ttk.Button(head,text=t,command=fn).pack(side='right',padx=3)
        self.banner=tk.StringVar(value='开始：输入适配体及靶标信息。');ttk.Label(self,textvariable=self.banner,padding=(19,4,19,8),foreground=TEAL,wraplength=1360).pack(fill='x')
        self.nb=ttk.Notebook(self);self.nb.pack(fill='both',expand=True,padx=14,pady=(0,8));self.pages=[]
        for t in ('1  项目 / 靶标','2  序列 / 变体','3  条件 / 判据','4  候选 / 结果','5  导出 / 说明'):
            outer=ttk.Frame(self.nb);self.nb.add(outer,text=t)
            if len(self.pages)<3:
                canvas=tk.Canvas(outer,bg=BG,highlightthickness=0);sb=ttk.Scrollbar(outer,orient='vertical',command=canvas.yview);canvas.configure(yscrollcommand=sb.set);sb.pack(side='right',fill='y');canvas.pack(side='left',fill='both',expand=True)
                p=ttk.Frame(canvas,padding=12);wid=canvas.create_window((0,0),window=p,anchor='nw');p.bind('<Configure>',lambda e,cv=canvas:cv.configure(scrollregion=cv.bbox('all')));canvas.bind('<Configure>',lambda e,cv=canvas,w=wid:cv.itemconfigure(w,width=e.width))
            else:p=ttk.Frame(outer,padding=12);p.pack(fill='both',expand=True)
            self.pages.append(p)
        self.project(self.pages[0]);self.sequence(self.pages[1]);self.conditions(self.pages[2]);self.results(self.pages[3]);self.output(self.pages[4]);self.nb.bind('<<NotebookTabChanged>>',lambda e:self.on_tab())
        foot=ttk.Frame(self,padding=(15,2,15,8));foot.pack(fill='x');self.status=tk.StringVar(value='就绪');ttk.Label(foot,textvariable=self.status,foreground=MUTED).pack(side='left');self.progress=ttk.Progressbar(foot,mode='determinate',length=160);self.progress.pack(side='right');ttk.Label(foot,text='结果为模型计算，不是实验数据  ',foreground=AMBER).pack(side='right')
    def group(self,p,title,row=None,col=None):
        f=ttk.LabelFrame(p,text=title,padding=12)
        if row is not None:f.grid(row=row,column=col,sticky='nsew',padx=6,pady=6)
        else:f.pack(fill='x',pady=6)
        f.columnconfigure(1,weight=1);return f
    def field(self,f,label,key,kind='str',opts=None):
        row=f.grid_size()[1];ttk.Label(f,text=label,wraplength=240).grid(row=row,column=0,sticky='w',pady=5,padx=(0,10));v=tk.StringVar();self.vars[key]=(v,kind)
        w=ttk.Combobox(f,textvariable=v,values=opts,state='readonly',width=24) if opts else ttk.Entry(f,textvariable=v,width=26)
        w.grid(row=row,column=1,sticky='ew',pady=5);return w
    def check(self,f,label,key):
        v=tk.BooleanVar();self.vars[key]=(v,'bool');ttk.Checkbutton(f,text=label,variable=v).grid(row=f.grid_size()[1],column=0,columnspan=2,sticky='w',pady=4)
    def text(self,f,label,key,height=3):
        row=f.grid_size()[1];ttk.Label(f,text=label).grid(row=row,column=0,columnspan=2,sticky='w',pady=(5,3));t=tk.Text(f,height=height,wrap='word',font=('Consolas',11),relief='solid',bd=1,undo=True,bg=WHITE,fg=INK);t.grid(row=row+1,column=0,columnspan=2,sticky='ew',pady=(0,5));self.texts[key]=t;return t
    def note(self,f,text):ttk.Label(f,text=text,foreground=MUTED,wraplength=520,justify='left').grid(row=f.grid_size()[1],column=0,columnspan=2,sticky='ew',pady=7)
    def columns(self,p):p.columnconfigure(0,weight=1,uniform='cols');p.columnconfigure(1,weight=1,uniform='cols');p.rowconfigure(0,weight=0)
    def project(self,p):
        self.columns(p);l=self.group(p,'适配体与项目',0,0);r=self.group(p,'靶标与SOP浓度口径',0,1)
        self.preset_var=tk.StringVar(value='自定义项目');ttk.Label(l,text='项目预设').grid(row=0,column=0,sticky='w');box=ttk.Combobox(l,state='readonly',values=['自定义项目','ATP 27 nt','Synthetic 42 nt','Synthetic 47 nt'],textvariable=self.preset_var);box.grid(row=0,column=1,sticky='ew');ttk.Button(l,text='载入所选预设（重置参数）',command=self.preset).grid(row=1,column=0,columnspan=2,sticky='ew',pady=(5,10))
        self.field(l,'项目 / Aptamer名称','title');self.field(l,'Aptamer材料','a_material',opts=['DNA','RNA']);self.field(l,'Blocker材料','b_material',opts=['DNA','RNA']);t=self.text(l,'Aptamer序列 5′→3′（支持FASTA）','aptamer',5);self.length_label=tk.StringVar(value='长度：—');ttk.Label(l,textvariable=self.length_label,foreground=TEAL).grid(row=l.grid_size()[1],column=0,columnspan=2,sticky='w');t.bind('<KeyRelease>',lambda e:self.update_length(True));t.bind('<<Paste>>',lambda e:self.after_idle(lambda:self.update_length(True)))
        self.note(l,'任意DNA/RNA适配体均可输入。不会自动将T换成U，也不会将旧靶标的Kd沿用到新序列；自定义预设默认Kd留空。')
        for lab,k,opts in [('靶标名称','target_name',None),('靶标类型','target_type',['small molecule','protein','nucleic acid','other']),('Kd与剂量共用单位','target_unit',['pM','nM','uM','mM','M']),('靶标 Kd（可空）','target_kd',None)]:self.field(r,lab,k,'optfloat' if k=='target_kd' else 'str',opts)
        self.text(r,'Kd文献或假设来源（有Kd时必填）','target_kd_note',3)
        for lab,k in [('样本输入 μL','sample_uL'),('识别阶段总体积 μL','recognition_uL'),('Cas阶段总体积 μL','cas_uL'),('关注输入浓度','focus_dose')]:self.field(r,lab,k,'float')
        self.field(r,'输入剂量列表（逗号分隔）','target_doses','list');self.check(r,'启用1:1互斥竞争平衡计算','model_enabled');self.note(r,'Kd为结合常数，不随加样体积稀释；靶标剂量以原始输入样本为准。程序仅计算识别阶段平衡，不把Cas稀释后的浓度作为靶标结合浓度。')
        ttk.Button(p,text='下一步：序列 / 变体 →',style='Primary.TButton',command=lambda:self.goto(1)).grid(row=1,column=1,sticky='e',padx=6,pady=12)
    def sequence(self,p):
        self.columns(p);l=self.group(p,'A. 参考链窗口与延长区',0,0);r=self.group(p,'B. 自动结构变体（基于未编辑REF）',0,1)
        for lab,k in [('A窗口起点下限（1起）','start_min'),('A窗口起点上限（0=全长）','start_max'),('最短互补区 nt','length_min'),('最长互补区 nt','length_max')]:self.field(l,lab,k,'int')
        self.field(l,'5′延长序列（可空）','extension_5');self.field(l,'3′延长序列（可空）','extension_3');self.note(l,'第一轮仅枚举完全互补参考链，不生成变体。先选一个或几个合理窗口，再进行详细编辑。延长区由用户提供，不自动拼接。')
        self.window_label=tk.StringVar(value='尚未选定参考窗口');ttk.Label(l,textvariable=self.window_label,foreground=TEAL,wraplength=510).grid(row=l.grid_size()[1],column=0,columnspan=2,sticky='w',pady=8)
        self.note(l,'手动编辑每行一种，均用原始B的5′坐标：sub:5:A;ins:8:TT / del:5:1 / replace:5:2:AGT。内环、凸起是设计拓扑而非预测结构。')
        self.text(l,'手动编辑（仅单一选定窗口）','manual_edits',5)
        self.check(r,'错配：逐位尝试其他3种碱基','sub_enabled');self.field(r,'允许错配位点（空=全部；-1末位）','sub_positions');self.field(r,'错配数量模式','substitution_mode','submode',opts=['最多N个','恰好N个']);self.field(r,'本轮错配数 N（1–300）','max_substitutions','int');self.field(r,'连续替换位点上限（0=不限）','max_consecutive_substitutions','int')
        self.check(r,'插入：逐间隙枚举所有碱基组合','ins_enabled');self.field(r,'在原B第p位之后（空=内部间隙）','ins_positions');self.field(r,'插入长度 nt（1–3，可多值）','ins_lengths','list')
        self.check(r,'删除：逐一删除指定长度','del_enabled');self.field(r,'删除起始位点（空=全部）','del_positions');self.field(r,'删除长度 nt（1–3，可多值）','del_lengths','list')
        self.check(r,'内环设计：内部片段替换','loop_enabled');self.field(r,'内部环起点（空=全部内部位点）','loop_positions');self.field(r,'A侧未配对长度 nt','loop_a_len','int');self.field(r,'B侧未配对长度 nt','loop_b_len','int');self.check(r,'组合两种不同编辑（不重叠，最多两项）','combined')
        self.note(r,'变体数量可能快速增长。超过候选上限时程序提示缩小范围，不静默丢弃。相同序列若来自不同坐标则保留设计来源。')
        buttons=ttk.Frame(p);buttons.grid(row=1,column=0,columnspan=2,sticky='ew',pady=9,padx=6)
        for text,fn,style in [('扫描参考链（使用第3页条件）',lambda:self.run('reference'),True),('选定窗口生成变体',lambda:self.run('variants',True),True),('全范围变体',lambda:self.run('variants'),False),('预览候选数量',self.count,False),('设置计算条件 →',lambda:self.goto(2),False)]:ttk.Button(buttons,text=text,command=fn,style='Primary.TButton' if style else 'TButton').pack(side='left',padx=(0,7))
    def conditions(self,p):
        self.columns(p);l=self.group(p,'热力学与反应条件',0,0);r=self.group(p,'逐项判定（阈值均可更改）',0,1)
        self.field(l,'计算引擎','backend',opts=['local_nn_reference','vienna','none']);self.check(l,'有延长区时允许用局部Kd作参考（忽略尾巴）','allow_local_tails')
        for lab,k in [('温度 °C','celsius'),('NaCl mM（识别阶段）','na_mM'),('KCl mM','k_mM'),('MgCl₂ mM','mg_mM'),('Aptamer总浓度 nM','a_nM'),('Blocker总浓度 nM','b_nM')]:self.field(l,lab,k,'float')
        self.note(l,'局部NN仅为DNA/DNA参考，Tm与ΔG使用不同盐校正范围；ΔG/Kd不含Mg及完整折叠。NUPACK/Vienna缺失或不支持条件时，不返回假结果。')
        self.field(l,'候选总数上限','max_generated','int');self.field(l,'完整引擎调用上限','max_engine_jobs','int');self.field(l,'盐扫描 mM','salt_sweep_mM','list');self.field(l,'靶标Kd敏感性（同单位）','target_kd_sensitivity','list')
        for lab,k in [('背景释放率上限 %','max_blank_pct'),('总释放率下限 %','goal_total_pct'),('净增量下限 pp','min_net_pp'),('净置换效率下限 %','min_displacement_pct')]:self.field(r,lab,k,'float')
        self.check(r,'综合评价要求完整引擎或用户实测Kd','require_full_or_measured');self.check(r,'综合评价要求完整Guide窗口','require_guide');self.check(r,'计算Guide序列兼容性','guide_enabled');cw=self.field(r,'Cas配置（Blocker为单链激活子）','cas_profile',opts=list(PROFILES));cw.bind('<<ComboboxSelected>>',lambda e:self.vars['spacer_length'][0].set(str(PROFILES[self.vars['cas_profile'][0].get()]['length'])));self.field(r,'Spacer长度 nt','spacer_length','int');self.field(r,'设计未配对nt上限（可空）','max_exposed_nt','optfloat')
        self.note(r,'综合结果：任何必需项失败→未达标；无失败但有NA→待计算；全部通过→模型达标（未实验验证）。总释放目标参与实际筛选，Guide只检查序列，不等于活性。')
        ttk.Button(r,text='计算目标可行性 / 预览',command=self.check_feasible).grid(row=r.grid_size()[1],column=0,columnspan=2,sticky='ew',pady=4)
        b=ttk.Frame(p);b.grid(row=1,column=0,columnspan=2,sticky='ew',padx=6,pady=10);ttk.Button(b,text='运行参考链扫描',style='Primary.TButton',command=lambda:self.run('reference')).pack(side='left',padx=4);ttk.Button(b,text='运行选定窗口变体',style='Primary.TButton',command=lambda:self.run('variants',True)).pack(side='left',padx=4);ttk.Button(b,text='返回序列设计',command=lambda:self.goto(1)).pack(side='left',padx=4)
    def results(self,p):
        bar=ttk.Frame(p);bar.pack(fill='x',pady=(0,6));self.result_meta=tk.StringVar(value='尚未运行');ttk.Label(bar,textvariable=self.result_meta,foreground=TEAL,font=('TkDefaultFont',11,'bold')).pack(side='left');self.filter_var=tk.StringVar(value='全部候选');combo=ttk.Combobox(bar,state='readonly',textvariable=self.filter_var,values=['全部候选','背景达标','全部模型判据达标','综合模型达标','待计算','未达标'],width=18);combo.pack(side='right');combo.bind('<<ComboboxSelected>>',lambda e:self.refresh_table())
        self.feas_label=tk.StringVar(value='');ttk.Label(p,textvariable=self.feas_label,foreground=AMBER,wraplength=1300).pack(fill='x',pady=(0,6))
        pane=ttk.Panedwindow(p,orient='vertical');pane.pack(fill='both',expand=True);table=ttk.Frame(pane);lower=ttk.Frame(pane);pane.add(table,weight=1);pane.add(lower,weight=2)
        self.tree=ttk.Treeview(table,columns=[q[0] for q in COLS],show='headings',height=7,selectmode='browse');sy=ttk.Scrollbar(table,orient='vertical',command=self.tree.yview);sx=ttk.Scrollbar(table,orient='horizontal',command=self.tree.xview);self.tree.configure(yscrollcommand=sy.set,xscrollcommand=sx.set)
        for k,t,w in COLS:self.tree.heading(k,text=t,command=lambda key=k:self.sort(key));self.tree.column(k,width=w,stretch=False,anchor='center')
        self.tree.tag_configure('fail',foreground=INK);self.tree.tag_configure('na',foreground=MUTED);self.tree.tag_configure('pass',foreground=GREEN);sy.pack(side='right',fill='y');sx.pack(side='bottom',fill='x');self.tree.pack(fill='both',expand=True);self.tree.bind('<<TreeviewSelect>>',lambda e:self.select())
        actions=ttk.Frame(lower);actions.pack(fill='x',pady=(5,5))
        for t,fn,style in [('以选中窗口设计变体',self.adopt,True),('返回参考结果',self.back_ref,False),('输入候选KdB',self.user_kd,False),('复制Blocker',self.copy_blocker,False),('复制crRNA',self.copy_guide,False),('盐扫描',lambda:self.scan('salt'),False),('温度扫描',lambda:self.scan('temperature'),False),('Kd敏感性',lambda:self.scan('kd'),False)]:ttk.Button(actions,text=t,command=fn,style='Primary.TButton' if style else 'TButton').pack(side='left',padx=(0,4))
        self.details_nb=ttk.Notebook(lower);self.details_nb.pack(fill='both',expand=True)
        df=ttk.Frame(self.details_nb);self.details_nb.add(df,text='逐项评价');self.checktree=ttk.Treeview(df,columns=('metric','value','threshold','state'),show='headings',height=8);self.checktree.pack(side='left',fill='both',expand=True,padx=(0,10));
        for k,t,w in [('metric','判定项',195),('value','计算值',106),('threshold','设定要求',140),('state','结论',115)]:self.checktree.heading(k,text=t);self.checktree.column(k,width=w,anchor='w')
        self.checktree.tag_configure('PASS',foreground=GREEN);self.checktree.tag_configure('FAIL',foreground=RED);self.checktree.tag_configure('NA',foreground=MUTED)
        self.detail_text=tk.Text(df,width=47,height=12,wrap='word',relief='flat',bg=WHITE,fg=INK,font=('TkDefaultFont',10),padx=9,pady=8);self.detail_text.pack(side='right',fill='both',expand=True)
        pf=ttk.Frame(self.details_nb);self.details_nb.add(pf,text='释放剂量曲线');self.fig=Figure(figsize=(7,3.4),dpi=100);self.ax=self.fig.add_subplot(111);self.fig.subplots_adjust(left=.12,right=.97,bottom=.2,top=.86);self.plot=FigureCanvasTkAgg(self.fig,master=pf);self.plot.get_tk_widget().pack(fill='both',expand=True)
        sf=ttk.Frame(self.details_nb);self.details_nb.add(sf,text='结构 / 配对');stbar=ttk.Frame(sf);stbar.pack(fill='x');self.view=tk.StringVar(value='设计拓扑');cb=ttk.Combobox(stbar,textvariable=self.view,state='readonly',values=['设计拓扑','预测双链 MFE','Aptamer MFE','Blocker MFE'],width=20);cb.pack(side='left');cb.bind('<<ComboboxSelected>>',lambda e:self.draw_structure());self.canvas=tk.Canvas(sf,bg=WHITE,highlightthickness=0,height=300);self.canvas.pack(fill='both',expand=True);self.canvas.bind('<Configure>',lambda e:self.draw_structure())
        gf=ttk.Frame(self.details_nb);self.details_nb.add(gf,text='核酸序列 / crRNA');self.guide_choice=tk.StringVar();self.guide_box=ttk.Combobox(gf,textvariable=self.guide_choice,state='readonly',width=44);self.guide_box.pack(anchor='w');self.guide_box.bind('<<ComboboxSelected>>',lambda e:self.show_guide());self.guide_text=self.scroll_text(gf,12)
        sc=ttk.Frame(self.details_nb);self.details_nb.add(sc,text='盐 / 温度 / Kd扫描');self.scan_text=self.scroll_text(sc,12)
    def scroll_text(self,p,height):
        f=ttk.Frame(p);f.pack(fill='both',expand=True);t=tk.Text(f,wrap='word',font=('Consolas',10),height=height,bg=WHITE,fg=INK,relief='flat',padx=10,pady=8);s=ttk.Scrollbar(f,orient='vertical',command=t.yview);t.configure(yscrollcommand=s.set);s.pack(side='right',fill='y');t.pack(fill='both',expand=True);return t
    def output(self,p):
        self.columns(p);l=self.group(p,'导出计算报告',0,0);r=self.group(p,'温度扫描 / 其他',0,1)
        self.field(l,'导出结构和曲线前N候选','export_top','int');self.note(l,'导出基于最后一次成功运行的配置。包含全部候选、独立判定、剂量点、序列及crRNA；SVG图为前N条及当前选中条目。修改配置后应重新计算。')
        ttk.Button(l,text='导出完整补充材料 ZIP',style='Primary.TButton',command=self.export).grid(row=l.grid_size()[1],column=0,columnspan=2,sticky='ew',pady=6)
        ttk.Button(l,text='保存选中候选计算 JSON',command=self.export_selected).grid(row=l.grid_size()[1],column=0,columnspan=2,sticky='ew',pady=4)
        for lab,k,typ in [('温度起点 °C','scan_tmin_C','float'),('温度终点 °C','scan_tmax_C','float'),('扫描点数','scan_points','int')]:self.field(r,lab,k,typ)
        self.note(r,'温度扫描需完整引擎，不能把局部Tm当作完整试管熔解曲线。旧版结构编辑器仍可独立打开。')
        helpbox=ttk.Frame(p);helpbox.grid(row=1,column=0,columnspan=2,sticky='nsew',padx=6,pady=6);p.rowconfigure(1,weight=1);t=self.scroll_text(helpbox,14);t.insert('1.0',HELP);t.configure(state='disabled')
    def goto(self,i):self.nb.select(i)
    def on_tab(self):
        if self.nb.index(self.nb.select())==3:self.draw_structure()
    def update_length(self,user_edit=False):
        text=''.join(''.join(x.split()) for x in self.texts['aptamer'].get('1.0','end').splitlines() if not x.startswith('>')).upper();self.length_label.set(f'长度：{len(text)} nt' if text else '长度：—')
        old=getattr(self,'sequence_identity','')
        if user_edit and old and old!=text:
            self.vars['target_kd'][0].set('');self.texts['target_kd_note'].delete('1.0','end');self.banner.set('适配体序列已修改：靶标Kd及其来源已清空，请重新确认；旧结果仍为原计算快照。')
            self.window=None;self.window_label.set('序列已改变，请重新扫描参考窗口。')
        self.sequence_identity=text
    def preset(self):
        if self.busy:return messagebox.showinfo('计算中','请完成当前计算后再载入预设。')
        p=self.preset_var.get();self.set_config(defaults(p if p!='自定义项目' else None));self.result=None;self.reference_result=None;self.window=None;self.selected_id=None;self.scans={};self.window_label.set('尚未选定参考窗口');self.refresh_table();self.banner.set('已载入新项目；请确认所有条件后重新计算。')
    def set_config(self,c):
        self.cfg=copy.deepcopy(c)
        for k,(v,kind) in self.vars.items():
            x=c[k];v.set(('恰好N个' if x=='exact' else '最多N个') if kind=='submode' else x if kind=='bool' else ', '.join(map(str,x)) if kind=='list' and isinstance(x,list) else '' if x is None else str(x))
        for k,t in self.texts.items():t.delete('1.0','end');t.insert('1.0',c[k])
        self.update_length()
    def get_config(self):
        c=copy.deepcopy(self.cfg)
        for k,(v,kind) in self.vars.items():
            x=v.get();c[k]=('exact' if x=='恰好N个' else 'up_to') if kind=='submode' else bool(x) if kind=='bool' else int(x) if kind=='int' else float(x) if kind=='float' else (float(x) if str(x).strip() else None) if kind=='optfloat' else str(x).strip()
        for k,t in self.texts.items():c[k]=t.get('1.0','end').strip()
        return validate(c)
    def save(self):
        try:c=self.get_config();f=filedialog.asksaveasfilename(defaultextension='.json',filetypes=[('AptCas project','*.json')],initialfile='AptCas_Project_v06.json');
        except Exception as e:messagebox.showerror('配置错误',str(e));return
        if f:Path(f).write_text(json.dumps(c,ensure_ascii=False,indent=2),encoding='utf-8');self.status.set('已保存项目配置')
    def load(self):
        if self.busy:return messagebox.showinfo('计算中','请完成当前计算后再载入配置。')
        f=filedialog.askopenfilename(filetypes=[('JSON','*.json')]);
        if not f:return
        try:
            c=json.loads(Path(f).read_text(encoding='utf-8-sig'));c=migrate_v05(c) if c.get('schema')=='AptCas.SmallMolecule.v0.5' else validate(c);self.set_config(c);self.result=None;self.reference_result=None;self.window=None;self.scans={};self.window_label.set('尚未选定参考窗口');self.refresh_table();self.goto(0);self.banner.set('已载入配置；请重新计算。')
        except Exception as e:messagebox.showerror('载入失败',str(e))
    def worker(self,kind,fn):
        if self.busy:messagebox.showinfo('计算中','当前任务尚未结束。');return
        self.busy=True;self.progress.configure(value=0);self.status.set('正在计算…');
        def work():
            try:self.queue.put(('done',kind,fn()))
            except Exception as e:self.queue.put(('error',kind,str(e)))
        threading.Thread(target=work,daemon=True).start()
    def poll(self):
        try:
            while True:
                item=self.queue.get_nowait();typ,kind,data=item
                if typ=='progress':self.progress['value']=100*data[0]/max(data[1],1);self.status.set(f'{data[0]+1}/{data[1]}  {data[2]}');continue
                self.busy=False;self.progress['value']=100 if typ=='done' else 0
                if typ=='error':self.status.set('任务未完成');messagebox.showerror('计算提示',data);continue
                if kind=='result':
                    self.result=data;self.cfg=copy.deepcopy(data['config']);self.scans={}
                    if data['mode']=='reference':self.reference_result=data
                    self.filter_var.set('全部候选');self.refresh_table();self.goto(3);self.status.set('计算完成；结果均为模型或设计信息。');self.banner.set('当前结果基于最近一次成功计算的参数快照。修改参数后需重新运行。')
                elif kind=='count':messagebox.showinfo('候选数量',str(data));self.status.set('预览完成')
                elif kind=='export':self.status.set('已导出：'+data);messagebox.showinfo('导出完成',data)
                elif kind.startswith('scan:'):
                    key=kind.split(':',1)[1];self.scans[key]=data;self.put(self.scan_text,json.dumps(data,ensure_ascii=False,indent=2));self.details_nb.select(4);self.status.set('扫描完成')
        except queue.Empty:pass
        self.after(100,self.poll)
    def run(self,mode,selected=False):
        try:
            c=self.get_config();w=self.window if selected else None
            if selected and w is None:raise ValueError('请先运行参考链扫描，并选择“以选中窗口设计变体”。')
            if selected and getattr(self,'window_identity',None)!=(c['aptamer'],c['a_material'],c['b_material']):raise ValueError('适配体序列或材料已修改，请重新选择参考链。')
            self.worker('result',lambda:screen(c,mode,w,lambda i,n,name:self.queue.put(('progress','result',(i,n,name)))))
        except Exception as e:messagebox.showerror('参数错误',str(e))
    def count(self):
        try:c=self.get_config();w=self.window;self.worker('count',lambda:f'参考链：{len(enumerate_designs(c))} 条\n'+('选定窗口' if w else '全范围')+f'变体（含参考）：{len(enumerate_designs(c,"variants",w))} 条')
        except Exception as e:messagebox.showerror('参数错误',str(e))
    def check_feasible(self):
        from aptcas.small_molecule import feasibility
        try:
            c=self.get_config();f=feasibility(c) if c['target_kd'] is not None and c['model_enabled'] else None
            messagebox.showinfo('理论可行性（非实验）',json.dumps(f,ensure_ascii=False,indent=2) if f else '未设置靶标Kd或未启用竞争模型。')
        except Exception as e:messagebox.showerror('参数错误',str(e))
    def filtered(self):
        if not self.result:return []
        f=self.filter_var.get();rs=self.result['candidates'];return [r for r in rs if f=='全部候选' or f=='背景达标' and r['checks']['blank']=='PASS' or f=='全部模型判据达标' and r['model_status']=='PASS' or f=='综合模型达标' and r['overall_status']=='MODEL_CRITERIA_MET_UNVALIDATED' or f=='待计算' and r['overall_status']=='NEEDS_CALCULATION' or f=='未达标' and r['overall_status']=='NOT_MET']
    def refresh_table(self):
        self.tree.delete(*self.tree.get_children());rs=self.filtered();self.rows_by_id={r['candidate']:r for r in rs}
        for r in rs:
            s=summary(r);v=[TYPES.get(s[k],s[k]) if k=='edit_type' else translate(k,s.get(k)) for k,_,_ in COLS];tag='pass' if r['overall_status']=='MODEL_CRITERIA_MET_UNVALIDATED' else 'na' if r['overall_status']=='NEEDS_CALCULATION' else 'fail';self.tree.insert('', 'end',iid=r['candidate'],values=v,tags=(tag,))
        if self.result:
            allr=self.result['candidates'];counts=Counter(r['overall_status'] for r in allr);mp=sum(r['model_status']=='PASS' for r in allr);self.result_meta.set(f'{"参考扫描" if self.result["mode"]=="reference" else "变体扫描"}  |  {len(allr)} 条  · 模型判据通过 {mp}  · 综合达标 {counts["MODEL_CRITERIA_MET_UNVALIDATED"]}  · 待计算 {counts["NEEDS_CALCULATION"]}  · 当前显示 {len(rs)}')
            f=self.result['feasibility'];mx=f.get('max_focus_total_pct') if f else None
            self.feas_label.set(f'模型约束：背景≤{f["blank_limit_pct"]:g}%，关注剂量 {f["focus_dose"]:g} {f["target_unit"]}；总释放理论上限 {fmt(mx)}%，目标 {f["goal_total_pct"]:g}%（{"模型内可达到" if f["goal_possible_in_model"] else "模型内不可达到"}）。非实验上限。' if f else '未启用或缺少Kd：释放指标为NA。')
        else:self.result_meta.set('尚未运行');self.feas_label.set('')
        if rs:
            key=self.selected_id if self.selected_id in self.rows_by_id else rs[0]['candidate'];self.tree.selection_set(key);self.tree.see(key);self.select()
        else:self.selected_id=None;self.checktree.delete(*self.checktree.get_children());self.put(self.detail_text,'无候选或筛选结果为空。');self.ax.clear();self.plot.draw_idle();self.canvas.delete('all');self.put(self.guide_text,'');self.guide_box['values']=[]
    def sort(self,key):
        rev=self.sort_reverse.get(key,False);self.sort_reverse[key]=not rev
        def val(i):
            v=summary(self.rows_by_id[i]).get(key);return (v is None,v if v is not None else 0)
        ids=list(self.tree.get_children());valid=[i for i in ids if summary(self.rows_by_id[i]).get(key) is not None];missing=[i for i in ids if i not in valid]
        for n,i in enumerate(sorted(valid,key=val,reverse=rev)+missing):self.tree.move(i,'',n)
    def selected(self):
        if not self.result or not self.selected_id:return None
        return next((r for r in self.result['candidates'] if r['candidate']==self.selected_id),None)
    def put(self,t,s):t.configure(state='normal');t.delete('1.0','end');t.insert('1.0',s);t.configure(state='disabled')
    def select(self):
        ss=self.tree.selection()
        if not ss:return
        self.selected_id=ss[0];r=self.selected();c=self.result['config'];g=r['guides'];self.checktree.delete(*self.checktree.get_children())
        for key,lab,val,thr in [('blank','背景释放',r['blank_pct'],f'≤ {c["max_blank_pct"]:g}%'),('total','总释放',r['focus_total_pct'],f'≥ {c["goal_total_pct"]:g}%'),('net_pp','净释放增量',r['focus_net_pp'],f'≥ {c["min_net_pp"]:g} pp'),('displacement','净置换效率',r['focus_displacement_pct'],f'≥ {c["min_displacement_pct"]:g}%'),('guide','完整Guide窗口',len(g),'至少1' if c['require_guide'] else '参考'),('affinity_evidence','完整引擎 / 用户实测Kd', '已有' if r['checks']['affinity_evidence']=='PASS' else '未完成','必需' if c['require_full_or_measured'] else '参考'),('exposure','Guide设计未配对nt',g[0]['designed_unpaired_nt'] if g else None,f'≤ {c["max_exposed_nt"]}' if c['max_exposed_nt'] is not None else '未启用')]:
            st=r['checks'][key];self.checktree.insert('', 'end',values=(lab,fmt(val),thr,LABELS.get(st,st)),tags=(st,))
        self.checktree.insert('', 'end',values=('综合模型评价','', '',LABELS[r['overall_status']]),tags=('FAIL' if r['overall_status']=='NOT_MET' else 'NA' if r['overall_status']=='NEEDS_CALCULATION' else 'PASS',))
        detail=f'{r["candidate"]}\n{TYPES.get(r["edit_type"],r["edit_type"])}  |  A:{r["start1"]}–{r["end1"]}\nB 5′→3′: {r["blocker"]}\n编辑: {r["operation"]}\n局部Tm: {fmt(r["local_Tm_C"])} °C; 局部ΔG: {fmt(r["local_DeltaG_ref_kcal_mol"])} kcal/mol\nKdB来源: {r["KdB_source"]}\n引擎: {r["engine_status"]}\n达到总释放目标的输入剂量: {fmt(r["input_for_total_goal"])} {c["target_unit"]}\n达到50%净置换的输入剂量: {fmt(r["input_for_50pct_displacement"])} {c["target_unit"]}\n以上为条件模型，不是实验。'
        self.put(self.detail_text,detail);draw_release(self.ax,r,c);self.plot.draw_idle();self.guide_box['values']=[f'{i+1} | window {q["coordinate_1"]} | unpaired {q["designed_unpaired_nt"]} nt' for i,q in enumerate(g)];self.guide_box.current(0) if g else self.guide_choice.set('无完整Guide窗口');self.show_guide();self.draw_structure()
    def draw_structure(self):
        if not hasattr(self,'canvas'):return
        cv=self.canvas;cv.delete('all');r=self.selected();w=max(cv.winfo_width(),400);h=max(cv.winfo_height(),220)
        if not r:return
        c=self.result['config'];v=self.view.get();seqs=[c['aptamer'],r['blocker']];mats=[c['a_material'],c['b_material']];db=r['designed_db'] if v=='设计拓扑' else r['predicted_db'] if v=='预测双链 MFE' else r['aptamer_mfe_db'] if v=='Aptamer MFE' else r['blocker_mfe_db']
        if v=='Aptamer MFE':seqs=seqs[:1];mats=mats[:1]
        elif v=='Blocker MFE':seqs=seqs[1:];mats=mats[1:]
        if not db:cv.create_text(w/2,h/2,text='NA — 结构引擎未计算 / 结果不可用',fill=MUTED);return
        a=analyze_structure(seqs,mats,db,'DESIGNED_NOT_PREDICTION' if v=='设计拓扑' else 'PREDICTED_MFE');g=geometry(a,max(1000,w),440);scale=min(w/g['width'],(h-35)/g['height']);ox=(w-g['width']*scale)/2;oy=(h-g['height']*scale)/2;point=lambda xy:(ox+xy[0]*scale,oy+xy[1]*scale)
        cv.create_text(12,12,anchor='nw',text=a['origin'],fill=MUTED)
        for p,q in g['backbones']:cv.create_line(*point(p),*point(q),fill='#c8d2d9')
        for l in g['links']:cv.create_line(*point(l['p1']),*point(l['p2']),fill='#9fb2be',dash=(3,3))
        for n in g['nodes']:
            x,y=point((n['x'],n['y']));rad=max(3,8*scale);cv.create_oval(x-rad,y-rad,x+rad,y+rad,outline='',fill=WHITE);cv.create_text(x,y,text=n['base'],fill=n['color'],font=('Consolas',max(8,int(14*scale)),'bold'))
            if n['local']==1 or n['local']%5==0:cv.create_text(x,y+max(10,22*scale),text=n['label'],fill=MUTED,font=('Consolas',8))
    def show_guide(self):
        r=self.selected();
        if not r:return
        c=self.result['config'];g=r['guides'];i=max(0,self.guide_box.current());s=f'Aptamer ({c["a_material"]}, {len(c["aptamer"])} nt)\n5′ {c["aptamer"]} 3′\n\nReference core (B)\n5′ {r["reference_B"]} 3′\n\nFull blocker ({c["b_material"]}, {len(r["blocker"])} nt)\n5′ {r["blocker"]} 3′\n{alignment_text(r["alignment"])}\n\n'
        if g:
            q=g[i];s+=f'{q["profile"]} | spacer {len(q["spacer_5to3"])} nt\nFull guide (RNA) 5′ {q["guide_5to3"]} 3′\nSpacer 5′ {q["spacer_5to3"]} 3′\n{alignment_text(q["alignment"])}\nDesigned unpaired: {q["designed_unpaired_nt"]} nt; longest: {q["designed_longest_unpaired_run"]}\nSequence-only compatibility, not Cas activity.\n'
        else:s+='Guide: '+r['guide_status']+'\nNo automatic extension.\n'
        self.put(self.guide_text,s)
    def adopt(self):
        r=self.selected()
        if not r:return
        c=self.result['config'];self.window_identity=(c['aptamer'],c['a_material'],c['b_material']);self.window=(r['start1'],r['core_length']);self.window_label.set(f'已选定参考窗口 A:{r["start1"]}–{r["end1"]}；参考B: {r["reference_B"]}');self.goto(1);self.banner.set('已选定原始参考窗口。配置编辑类型后，点击“选定窗口生成变体”。')
    def back_ref(self):
        if self.busy:return
        if not self.reference_result:messagebox.showinfo('提示','尚无参考链扫描结果');return
        self.result=self.reference_result;self.scans={};self.filter_var.set('全部候选');self.refresh_table()
    def user_kd(self):
        r=self.selected()
        if not r or self.busy:return
        k=simpledialog.askfloat('候选 KdB','输入KdB (nM)，必须 >0',minvalue=1e-12,parent=self)
        if k is None:return
        source=simpledialog.askstring('来源','注明测量条件/文献/假设（不要将估算填写成实测）',parent=self)
        if not source:return
        measured=messagebox.askyesno('数据性质','该Kd是否为此确切序列和条件下的实测值？\n是=实测；否=假设或参考值。')
        c=copy.deepcopy(self.result['config']);rec=kd_record(c,r,k,source);rec['kind']='measured' if measured else 'assumed';c['measured_kdb_rows']=[q for q in c['measured_kdb_rows'] if not(q.get('aptamer')==rec['aptamer'] and q.get('blocker')==rec['blocker'] and q.get('conditions')==rec['conditions'])]+[rec]
        self.cfg['measured_kdb_rows']=copy.deepcopy(c['measured_kdb_rows']);self.worker('result',lambda:screen(c,self.result['mode'],self.result['window']))
    def copy_blocker(self):
        r=self.selected()
        if r:self.clipboard_clear();self.clipboard_append(r['blocker']);self.status.set('已复制Blocker序列')
    def copy_guide(self):
        r=self.selected()
        if r and r['guides']:self.clipboard_clear();self.clipboard_append(r['guides'][max(0,self.guide_box.current())]['guide_5to3']);self.status.set('已复制crRNA序列')
        else:messagebox.showinfo('提示','没有完整Guide窗口')
    def scan(self,kind):
        r=self.selected()
        if not r:return
        result=copy.deepcopy(self.result)
        try:
            c=self.get_config();# Scans use the selected result's physical conditions, with scan grid only editable.
            for key in ['salt_sweep_mM','target_kd_sensitivity','scan_tmin_C','scan_tmax_C','scan_points']:result['config'][key]=c[key]
            self.worker('scan:'+r['candidate']+'_'+kind,lambda:selected_scans(result,r['candidate'],kind))
        except Exception as e:messagebox.showerror('扫描设置错误',str(e))
    def export(self):
        if not self.result:messagebox.showinfo('提示','先完成计算');return
        f=filedialog.asksaveasfilename(defaultextension='.zip',filetypes=[('ZIP','*.zip')],initialfile='AptCas_1.0_RC1_Model_Report.zip')
        if not f:return
        result=copy.deepcopy(self.result);selected=self.selected_id;scans=copy.deepcopy(self.scans)
        try:export_top=int(self.vars['export_top'][0].get());assert 1<=export_top<=50
        except Exception:messagebox.showerror('导出参数','导出前N条需为1–50');return
        def write():atomic_write(f,bundle(result,selected,scans,export_top=export_top));return f
        self.worker('export',write)
    def export_selected(self):
        r=self.selected()
        if not r:return
        f=filedialog.asksaveasfilename(defaultextension='.json',initialfile=r['candidate']+'.json')
        if f:Path(f).write_text(json.dumps({'config':self.result['config'],'candidate':r},ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8');self.status.set('已保存候选记录')
    def show_engines(self):messagebox.showinfo('外部结构引擎',json.dumps(capabilities(),ensure_ascii=False,indent=2)+'\n\n局部NN参考模式不依赖这些引擎。')
    def open_legacy(self):subprocess.Popen([sys.executable,str(Path(__file__).resolve().parent/'legacy_desktop.py')])

if __name__=='__main__':UnifiedApp().mainloop()
