# -*- coding: utf-8 -*-
"""AptCas 0.7.3: continuous candidate studio. Preserves the tested 0.6 core and legacy UI."""
from __future__ import annotations
import copy, json, queue, tempfile, zipfile, csv, io, math, hashlib
from pathlib import Path
from types import SimpleNamespace
import tkinter as tk
from tkinter import ttk, filedialog, messagebox, simpledialog
from unified_lab import UnifiedApp, BG, WHITE, TEAL, INK, MUTED, AMBER, GREEN, RED, LABELS, fmt
from aptcas import DISPLAY_VERSION
from aptcas.ui_labels import translate_static
from aptcas.export import csv_bytes, json_bytes
from aptcas.provenance import attach_provenance, environment, atomic_path, atomic_write
from aptcas.studio import BatchPlan, selected_positions, preview
from aptcas.unified import validate, evaluate, kd_record, capabilities, edit_specs
from aptcas.sequences import revcomp
from aptcas.unified_export import summary, draw_tradeoff
from aptcas.offset import DEFAULT_OFFSET, validate_offset, count_offset
from aptcas.small_molecule import feasibility
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from aptcas.sequences import apply_edits

class StudioApp(UnifiedApp):
    def __init__(self,english_labels=False):
        self.english_labels=english_labels
        self.history=[];self.jobs={};self.job_number=0;self.current_job=None;self.current_history=None
        self.parent_record=None;self.studio_config=None;self.region=set();self.drag_start=None;self.drag_base=set();self.preview_after=None
        self.archive_dir=tempfile.TemporaryDirectory(prefix='aptcas07_');self.svars={}
        super().__init__();self.title(f'AptCas Design Lab {DISPLAY_VERSION} — Offset Blocker Design')
        self.protocol('WM_DELETE_WINDOW',self.close_studio)
        if self.english_labels:translate_static(self)
    def close_studio(self):
        if self.busy and not messagebox.askyesno('计算中','关闭会终止当前任务，未导出的会话历史将丢失。是否关闭？'):return
        self.destroy();self.archive_dir.cleanup()
    def build(self):
        super().build()
        self.nb.tab(3,text='4 候选 / 连续优化')
        of=ttk.Frame(self.pages[1]);of.grid(row=2,column=0,columnspan=2,sticky='ew',padx=6,pady=(0,8));ttk.Button(of,text='错位互补设计 · 固定Blocker总长',command=self.offset_dialog,style='Primary.TButton').pack(side='left');ttk.Label(of,text='独立设置完美互补长度、位置和悬垂方向；无需先做错配。',foreground=MUTED).pack(side='left',padx=10)
        def relabel(w):
            if isinstance(w,ttk.Label):
                t=w.cget('text')
                if t=='候选总数上限':w.configure(text='初次扫描单批数量（最多5000）')
                elif t=='完整引擎调用上限':w.configure(text='完整引擎单批调用上限')
                elif t.startswith('变体数量可能快速增长。'):w.configure(text='初次扫描与全范围变体可分批计算。建议在第4页选中候选后用鼠标拖选编辑区域，避免无意义的组合。')
            for q in w.winfo_children():relabel(q)
        relabel(self.pages[1]);relabel(self.pages[2])
        self.banner.set('设置项目、参考窗口和计算条件一次；之后在候选页直接拖选、编辑、计算。')
    def results(self,p):
        super().results(p)
        pane=next(w for w in p.winfo_children() if isinstance(w,ttk.Panedwindow));self.result_pane=pane
        hist=ttk.Frame(p);hist.pack(fill='x',pady=(0,5),before=pane)
        ttk.Label(hist,text='计算历史').pack(side='left',padx=(0,5));self.hist_var=tk.StringVar(value='尚无批次');self.hist_box=ttk.Combobox(hist,state='readonly',textvariable=self.hist_var,width=44,values=[]);self.hist_box.pack(side='left',padx=3);self.hist_box.bind('<<ComboboxSelected>>',lambda e:self.show_history(self.hist_box.current()))
        self.more_button=ttk.Button(hist,text='继续下一批',command=self.next_batch,style='Primary.TButton',state='disabled');self.more_button.pack(side='left',padx=5)
        ttk.Button(hist,text='导出全部历史',command=self.export_history).pack(side='left',padx=3)
        ttk.Button(hist,text='错位设计',command=lambda:self.offset_dialog(True)).pack(side='left',padx=3)
        self.batch_status=tk.StringVar(value='');ttk.Label(hist,textvariable=self.batch_status,foreground=TEAL).pack(side='left',padx=7)
        # Existing button dispatches to our adopt override. Relabel it for clarity.
        for w in self.details_nb.master.winfo_children():
            if isinstance(w,ttk.Frame):
                for q in w.winfo_children():
                    if isinstance(q,ttk.Button) and q.cget('text')=='以选中窗口设计变体':q.configure(text='优化选中候选 →')
        self.studio_tab=ttk.Frame(self.details_nb);self.details_nb.add(self.studio_tab,text='连续优化 · 拖选区域');self.make_studio(self.studio_tab)
        tf=ttk.Frame(self.details_nb);self.trade_tab=tf;self.details_nb.add(tf,text='背景 / 总释放');self.trade_fig=Figure(figsize=(7,3.4),dpi=100);self.trade_ax=self.trade_fig.add_subplot(111);self.trade_fig.subplots_adjust(left=.12,right=.96,bottom=.19,top=.87);self.trade_plot=FigureCanvasTkAgg(self.trade_fig,master=tf);self.trade_plot.get_tk_widget().pack(fill='both',expand=True)
        self.details_nb.bind('<<NotebookTabChanged>>',self.trade_tab_changed,add='+')
        # Add a display-only sequence diagnostic filter. Exports still contain every design.
        bar=p.winfo_children()[0]
        for w in bar.winfo_children():
            if isinstance(w,ttk.Combobox):w['values']=(*w['values'],'错位：无额外连续配对')
    def trade_tab_changed(self,event=None):
        if self.details_nb.select()==str(self.trade_tab):
            self.after_idle(lambda:self.result_pane.sashpos(0,min(185,max(100,self.result_pane.winfo_height()//3))))
    def filtered(self):
        if self.result and self.filter_var.get()=='错位：无额外连续配对':
            return [r for r in self.result['candidates'] if r.get('offset_register_extra_wc_bp')==0 and r.get('offset_longest_wc_run_bp',0)<=r.get('designed_wc_bp',0)]
        return super().filtered()
    def offset_dialog(self,from_result=False):
        """New search from current project or saved batch, without leaving the results page."""
        if self.busy:return
        try:
            if from_result and not self.result:raise ValueError('先运行一个批次，或在第2页启动错位扫描。')
            c=copy.deepcopy(self.result['config']) if from_result else self.get_config()
        except Exception as e:return messagebox.showerror('参数错误',str(e))
        n=len(c['aptamer']);o={**DEFAULT_OFFSET,**c.get('offset',{})};o['core_max']=min(n,o['total_length'],o['core_max']);o['core_min']=min(o['core_min'],o['core_max']);o['start_min']=min(n,o['start_min']);o['start_max']=min(n,o['start_max'])
        if o['start_max'] and o['start_max']<o['start_min']:o['start_max']=0
        d=tk.Toplevel(self);d.title('错位互补设计 · Offset Blocker');d.transient(self);d.grab_set();d.resizable(True,False)
        f=ttk.Frame(d,padding=15);f.pack(fill='both',expand=True);f.columnconfigure(1,weight=1);f.columnconfigure(3,weight=1)
        ttk.Label(f,text='固定总长度 · 连续完美互补核心 · 自动分配悬垂',font=('TkDefaultFont',13,'bold'),foreground=TEAL).grid(row=0,column=0,columnspan=4,sticky='w',pady=(0,6))
        ttk.Label(f,text=f'{c["title"]}  |  A: {n} nt  |  {c["target_name"] or "Target"}  |  Kd: {fmt(c["target_kd"])} {c["target_unit"]}',foreground=MUTED).grid(row=1,column=0,columnspan=4,sticky='w',pady=(0,7))
        ov={};cv={};direction_labels={'5prime':'5′ tail only','3prime':'3′ tail only','ends':'Each end separately','all_splits':'All tail splits'} if self.english_labels else {'5prime':'仅5′端','3prime':'仅3′端','ends':'5′端 / 3′端分别','all_splits':'所有分配（含双端）'};reverse={v:k for k,v in direction_labels.items()}
        def field(row,col,lab,key,val,store,opts=None):
            ttk.Label(f,text=lab).grid(row=row,column=col,sticky='w',padx=(0,6),pady=4);v=store[key]=tk.StringVar(value=str(val));w=ttk.Combobox(f,textvariable=v,values=opts,state='readonly',width=21) if opts else ttk.Entry(f,textvariable=v,width=21);w.grid(row=row,column=col+1,sticky='ew',padx=(0,14),pady=4)
        field(2,0,'Blocker总长度 nt','total_length',o['total_length'],ov);field(2,2,'悬垂方向','direction',direction_labels[o['direction']],ov,list(direction_labels.values()))
        field(3,0,'最短完美互补 bp','core_min',o['core_min'],ov);field(3,2,'最长完美互补 bp','core_max',o['core_max'],ov)
        field(4,0,'A起点下限（1起）','start_min',o['start_min'],ov);field(4,2,'A起点上限（0=全长）','start_max',o['start_max'],ov)
        base='T' if c['b_material']=='DNA' else 'U'
        field(5,0,'5′尾模板（重复/截取）','motif_5',o['motif_5'] or base,ov);field(5,2,'3′尾模板（重复/截取）','motif_3',o['motif_3'] or base,ov)
        ttk.Label(f,text='每个窗口重新设计反向互补核心；不直接平移旧序列。尾模板按5′→3′重复后截取；不保证真实不配对。',foreground=MUTED,wraplength=760).grid(row=6,column=0,columnspan=4,sticky='w',pady=(2,8))
        ttk.Separator(f).grid(row=7,column=0,columnspan=4,sticky='ew',pady=4)
        field(8,0,'计算引擎','backend',c['backend'],cv,['local_nn_reference','vienna','none']);field(8,2,'每批候选数','batch_size',min(500,c['max_generated']),cv)
        field(9,0,'背景上限 %','max_blank_pct',c['max_blank_pct'],cv);field(9,2,'总释放目标 %','goal_total_pct',c['goal_total_pct'] if 'offset' in c else 90,cv)
        field(10,0,f'关注输入剂量 {c["target_unit"]}','focus_dose',c['focus_dose'],cv)
        tails=tk.BooleanVar(value=c['allow_local_tails']);ttk.Checkbutton(f,text='允许忽略尾巴的局部Kd参考（非完整模型）',variable=tails).grid(row=11,column=0,columnspan=4,sticky='w',pady=4)
        ttk.Label(f,text='未勾选时，有尾链的局部Kd不会用于释放计算；可用完整引擎或实测Kd。Cas暴露仍为序列检查。',foreground=MUTED,wraplength=760).grid(row=12,column=0,columnspan=4,sticky='w')
        msg=tk.StringVar();ttk.Label(f,textvariable=msg,foreground=TEAL,wraplength=760,justify='left').grid(row=13,column=0,columnspan=4,sticky='ew',pady=9)
        def read():
            cc=copy.deepcopy(c);cc['offset']={k:v.get() for k,v in ov.items()};cc['offset']['direction']=reverse[cc['offset']['direction']];cc.update({k:v.get() for k,v in cv.items() if k!='batch_size'});cc['allow_local_tails']=tails.get();cc['extension_5']=cc['extension_3']='';cc=validate(cc);cc['offset']=validate_offset(cc);size=int(cv['batch_size'].get());
            if not 1<=size<=5000:raise ValueError('每批候选数须为1–5000')
            return cc,size
        def preview_now(*_):
            try:
                cc,size=read();count=count_offset(cc);batch=min(size,cc['max_engine_jobs']) if cc['backend'] in ('vienna','nupack') else size
                if not count:raise ValueError('没有合法窗口')
                ff=feasibility(cc) if cc['model_enabled'] and cc['target_kd'] is not None else None
                if self.english_labels:
                    txt=f'{count:,} designs · up to {batch} per batch · {(count+batch-1)//batch:,} batches (no truncation)'
                    if ff:txt+=f'\nExclusive-equilibrium model: total-free upper bound {fmt(ff["max_focus_total_pct"])}% · '+('goal feasible within model' if ff['goal_possible_in_model'] else 'goal not feasible within model; design screening remains possible')
                    if cc['backend']=='local_nn_reference' and not cc['allow_local_tails']:txt+='\nTailed designs may have NA release values; missing values are not imputed.'
                else:
                    txt=f'候选 {count:,} 条 · 每批最多 {batch} · 共 {(count+batch-1)//batch:,} 批（不截断）'
                    if ff:txt+=f'\n现有互斥平衡模型：总释放上限 {fmt(ff["max_focus_total_pct"])}% · '+('模型内可达目标' if ff['goal_possible_in_model'] else '模型内不可达目标；仍可筛选结构')
                    if cc['backend']=='local_nn_reference' and not cc['allow_local_tails']:txt+='\n带尾候选的释放值可能为NA；不会用假值填充。'
                msg.set(txt)
            except Exception as e:msg.set(('Parameter error: ' if self.english_labels else '参数提示：')+str(e))
        def start():
            try:
                cc,size=read();plan=BatchPlan(cc,'offset',batch_size=size)
                if plan.total>100000 and not messagebox.askyesno('候选规模较大',f'{plan.total:,} 条候选，逐批计算可能耗时较长。继续？',parent=d):return
                if not from_result:
                    self.cfg['offset']=copy.deepcopy(cc['offset'])
                    for key in ('goal_total_pct','max_blank_pct','focus_dose','backend','allow_local_tails'):
                        if key in self.vars:self.vars[key][0].set(cc[key])
                d.destroy();self.begin_job(plan)
            except Exception as e:messagebox.showerror('错位设计错误',str(e),parent=d)
        self.offset_vars=ov;self.offset_calc_vars=cv;self.offset_preview=msg;self.offset_start=start;self.offset_window=d;self.offset_allow_tails=tails
        for v in [*ov.values(),*cv.values(),tails]:v.trace_add('write',preview_now)
        ttk.Button(f,text='取消',command=d.destroy).grid(row=14,column=0,columnspan=2,sticky='ew',padx=(0,12));ttk.Button(f,text='生成并计算第一批',command=start,style='Primary.TButton').grid(row=14,column=2,columnspan=2,sticky='ew');preview_now()
        if self.english_labels:
            d.title('Offset blocker design');translate_static(d)
    def refresh_table(self):
        super().refresh_table()
        if self.result and self.result['mode']=='offset':self.result_meta.set(self.result_meta.get().replace('变体扫描','错位互补扫描',1))
        if hasattr(self,'trade_ax'):
            if self.result:draw_tradeoff(self.trade_ax,self.result['candidates'],self.result['config'])
            else:self.trade_ax.clear();self.trade_ax.text(.5,.5,'Run a candidate batch first',ha='center',va='center',transform=self.trade_ax.transAxes)
            self.trade_plot.draw_idle()
    def select(self):
        super().select();r=self.selected()
        if r and r.get('offset_note'):
            s=self.detail_text.get('1.0','end').rstrip()
            s+=f'\n\n错位设计：核心 {r["designed_wc_bp"]} bp；5′尾 {r["tail_5_nt"]} nt；3′尾 {r["tail_3_nt"]} nt。\n5′尾：{r["tail_5"] or "—"}\n3′尾：{r["tail_3"] or "—"}\n同一配准可能额外连续配对 {fmt(r["offset_register_extra_wc_bp"])} bp；全序列最长连续WC {r["offset_longest_wc_run_bp"]} bp；尾部最长连续WC {r["offset_tail_longest_wc_run_bp"]} bp。\n序列诊断不等于真实结构；尾部可能重新配对。'
            self.put(self.detail_text,s)
    def sv(self,k,value):
        v=tk.BooleanVar(value=value) if isinstance(value,bool) else tk.StringVar(value=str(value));self.svars[k]=v
        v.trace_add('write',lambda *_:self.schedule_preview());return v
    def make_studio(self,p):
        # Scrollable panel fits smaller displays; independent of page-2/3 widgets.
        toolbar=ttk.Frame(p,padding=(6,3));toolbar.pack(side='bottom',fill='x');holder=ttk.Frame(p);holder.pack(fill='both',expand=True)
        sty=ttk.Style(self);sty.configure('Studio.TButton',padding=(7,3));sty.configure('StudioPrimary.TButton',padding=(9,4),background=TEAL,foreground='white');sty.map('StudioPrimary.TButton',background=[('active','#33818f')])
        outer=tk.Canvas(holder,bg=BG,highlightthickness=0);sb=ttk.Scrollbar(holder,orient='vertical',command=outer.yview);outer.configure(yscrollcommand=sb.set);sb.pack(side='right',fill='y');outer.pack(fill='both',expand=True)
        f=ttk.Frame(outer,padding=(9,5));wid=outer.create_window((0,0),window=f,anchor='nw');f.bind('<Configure>',lambda e:outer.configure(scrollregion=outer.bbox('all')));outer.bind('<Configure>',lambda e:outer.itemconfigure(wid,width=e.width))
        self.parent_label=tk.StringVar(value='请先在上方候选表中选中一条链，再点击“优化选中候选”。');ttk.Label(f,textvariable=self.parent_label,foreground=TEAL,font=('TkDefaultFont',11,'bold'),wraplength=1160).pack(fill='x',pady=(0,3))
        strip=ttk.Frame(f);strip.pack(fill='x');self.base_canvas=tk.Canvas(strip,height=83,bg=WHITE,highlightthickness=1,highlightbackground='#cbd9df');xs=ttk.Scrollbar(strip,orient='horizontal',command=self.base_canvas.xview);self.base_canvas.configure(xscrollcommand=xs.set);self.base_canvas.pack(fill='x');xs.pack(fill='x');self.base_canvas.bind('<Button-1>',self.drag_begin);self.base_canvas.bind('<B1-Motion>',self.drag_move);self.base_canvas.bind('<ButtonRelease-1>',self.drag_end);self.base_canvas.bind('<Configure>',lambda e:self.paint_bases())
        rr=ttk.Frame(f);rr.pack(fill='x',pady=(2,4));self.region_label=tk.StringVar(value='鼠标拖选碱基；Shift+拖选可添加不连续区。');ttk.Label(rr,textvariable=self.region_label,foreground=TEAL).pack(side='left');ttk.Button(rr,text='全选',command=lambda:self.set_region('all'),style='Studio.TButton').pack(side='right',padx=2);ttk.Button(rr,text='清空',command=lambda:self.set_region('none'),style='Studio.TButton').pack(side='right',padx=2)
        g=ttk.Frame(f);g.pack(fill='x');g.columnconfigure(0,weight=1);g.columnconfigure(1,weight=1);l=ttk.LabelFrame(g,text='在选区内自动编辑',padding=(7,4));l.grid(row=0,column=0,sticky='nsew',padx=(0,5));r=ttk.LabelFrame(g,text='延长区与本轮计算',padding=(7,4));r.grid(row=0,column=1,sticky='nsew');l.columnconfigure(2,weight=1);r.columnconfigure(1,weight=1)
        def editrow(row,key,label,numkey,default,opts):
            ttk.Checkbutton(l,text=label,variable=self.sv(key,key!='loop_enabled')).grid(row=row,column=0,sticky='w',padx=(0,7));ttk.Combobox(l,textvariable=self.sv(numkey,default),values=opts,width=7,state='readonly').grid(row=row,column=1,sticky='w')
        ttk.Checkbutton(l,text='错配（每位其他3种碱基）',variable=self.sv('sub_enabled',True)).grid(row=0,column=0,sticky='w',padx=(0,7))
        subbox=ttk.Frame(l);subbox.grid(row=0,column=1,columnspan=2,sticky='w')
        ttk.Combobox(subbox,textvariable=self.sv('substitution_mode','最多N个'),values=['最多N个','恰好N个'],width=9,state='readonly').pack(side='left',padx=(0,3))
        ttk.Spinbox(subbox,textvariable=self.sv('max_substitutions',1),from_=1,to=300,width=5).pack(side='left')
        ttk.Label(l,text='连续替换位点上限（0=不限）').grid(row=1,column=0,sticky='w')
        ttk.Spinbox(l,textvariable=self.sv('max_consecutive_substitutions',0),from_=0,to=300,width=7).grid(row=1,column=1,sticky='w')
        editrow(2,'ins_enabled','插入（选区内间隙）','ins_lengths','1',['1','2','3','1,2','1,2,3']);editrow(3,'del_enabled','删除（整个片段在选区内）','del_lengths','1',['1','2','3','1,2','1,2,3'])
        ttk.Checkbutton(l,text='内环（A/B未配对长度）',variable=self.sv('loop_enabled',False)).grid(row=4,column=0,sticky='w');lr=ttk.Frame(l);lr.grid(row=4,column=1,columnspan=2,sticky='w');ttk.Combobox(lr,textvariable=self.sv('loop_a_len',2),values=[1,2,3],width=4,state='readonly').pack(side='left');ttk.Label(lr,text=' / ').pack(side='left');ttk.Combobox(lr,textvariable=self.sv('loop_b_len',2),values=[1,2,3],width=4,state='readonly').pack(side='left')
        ttk.Checkbutton(l,text='组合两种新编辑（不冲突）',variable=self.sv('combined',False)).grid(row=5,column=0,columnspan=3,sticky='w')
        for i,(key,label,value) in enumerate([('extension_5','5′延长序列',''),('extension_3','3′延长序列','')]):
            ttk.Label(r,text=label).grid(row=i,column=0,sticky='w',pady=2,padx=(0,6));ttk.Entry(r,textvariable=self.sv(key,value),width=24).grid(row=i,column=1,sticky='ew',pady=2)
        ttk.Label(r,text='计算引擎').grid(row=2,column=0,sticky='w');ttk.Combobox(r,textvariable=self.sv('backend','local_nn_reference'),values=['local_nn_reference','vienna','none'],state='readonly',width=22).grid(row=2,column=1,sticky='ew')
        ttk.Checkbutton(r,text='允许局部Kd参考（忽略尾巴，非完整结构）',variable=self.sv('allow_local_tails',False)).grid(row=3,column=0,columnspan=2,sticky='w');ttk.Label(r,text='单批数量（1–5000）').grid(row=4,column=0,sticky='w');ttk.Entry(r,textvariable=self.sv('batch_size',500),width=9).grid(row=4,column=1,sticky='w')
        buttons=toolbar;self.preview_label=tk.StringVar(value='候选数：—');ttk.Label(buttons,textvariable=self.preview_label,foreground=TEAL,font=('TkDefaultFont',10,'bold'),wraplength=510,justify='left').pack(side='left');ttk.Button(buttons,text='本轮条件 / 判据',command=self.studio_conditions,style='Studio.TButton').pack(side='right',padx=3);ttk.Button(buttons,text='仅延长 / 重算选中链',command=lambda:self.start_studio(True),style='Studio.TButton').pack(side='right',padx=3);ttk.Button(buttons,text='生成并计算第一批',command=lambda:self.start_studio(False),style='StudioPrimary.TButton').pack(side='right',padx=3)
        ttk.Label(f,text='错配数N指本轮新增替换数，保留父链作对照；连续上限按原始B坐标统计本轮与已有替换。Shift+拖选可选多个区域。插入仅在相邻选中碱基之间，延长由用户输入。',foreground=MUTED,wraplength=1160).pack(fill='x',pady=(3,0))
    def paint_bases(self):
        if not hasattr(self,'base_canvas'):return
        cv=self.base_canvas;cv.delete('all');r=self.parent_record
        if not r:cv.create_text(15,30,anchor='w',text='选中候选后在这里拖动鼠标。',fill=MUTED);return
        ref=r['reference_B'];n=len(ref);self.cell=29;self.left=108
        cv.configure(scrollregion=(0,0,max(cv.winfo_width(),self.left+n*self.cell+35),83));cv.create_text(8,13,anchor='w',text='B坐标',fill=MUTED);cv.create_text(8,36,anchor='w',text='原始 B 5′',fill=INK);cv.create_text(8,61,anchor='w',text='当前核心',fill=INK)
        spec='' if r['operation']=='reference' else r['operation'];v=apply_edits(ref,spec,self.studio_config['b_material']);mapped={j:v.sequence[i] for i,j in enumerate(v.reference_map) if j is not None}
        for i,b in enumerate(ref):
            x=self.left+i*self.cell;p=i+1;fill='#cce7eb' if p in self.region else '#f5f7f8';cv.create_rectangle(x+1,21,x+self.cell-1,73,outline='#e1e8eb',fill=fill);cv.create_text(x+self.cell/2,12,text=str(p),fill=MUTED,font=('Consolas',9));cv.create_text(x+self.cell/2,34,text=b,fill=INK,font=('Consolas',13,'bold'));a=mapped.get(i,'–');cv.create_text(x+self.cell/2,61,text=a,fill=RED if a!=b else INK,font=('Consolas',13,'bold'))
        cv.create_text(self.left+n*self.cell+5,34,text='3′',anchor='w',fill=MUTED)
        # Stored insertion locations remain in the parent's operation text and actual sequence.
    def base_at(self,event,clamp=False):
        if not self.parent_record:return None
        n=len(self.parent_record['reference_B']);p=math.floor((self.base_canvas.canvasx(event.x)-self.left)/self.cell)+1
        return max(1,min(n,p)) if clamp else p if 1<=p<=n else None
    def drag_begin(self,e):
        p=self.base_at(e)
        if p is None:return
        self.drag_start=p;self.drag_base=set(self.region) if e.state & 0x0001 else set();self.region=self.drag_base|{p};self.update_region(False)
    def drag_move(self,e):
        if self.drag_start is None:return
        p=self.base_at(e,True);self.region=self.drag_base|selected_positions(self.drag_start,p,len(self.parent_record['reference_B']));self.update_region(False)
    def drag_end(self,e):
        if self.drag_start is not None:self.drag_move(e);self.drag_start=None;self.schedule_preview()
    def set_region(self,kind):
        if not self.parent_record:return
        self.region=set(range(1,len(self.parent_record['reference_B'])+1)) if kind=='all' else set();self.update_region()
    def update_region(self,do_preview=True):
        self.paint_bases();ps=sorted(self.region);self.region_label.set(f'已选 {len(ps)} nt：'+(','.join(map(str,ps)) if len(ps)<=32 else f'{ps[0]}…{ps[-1]}（{len(ps)}位）')+'  |  拖选 / Shift+拖选追加');
        if do_preview:self.schedule_preview()
    def adopt(self):
        if self.busy:return
        r=self.selected()
        if not r:return
        self.parent_record=copy.deepcopy(r);self.studio_config=copy.deepcopy(self.result['config']);c=self.studio_config
        # Offset batches have candidate-specific tails; restore the selected record, not the batch defaults.
        for key in ('tail_5','tail_3'):
            if key in r:c['extension_'+key[-1]]=r[key]
        self.window=(r['start1'],r['core_length']);self.window_identity=(c['aptamer'],c['a_material'],c['b_material']);self.window_label.set(f'当前参考窗口 A:{r["start1"]}–{r["end1"]}')
        self.parent_label.set(f'{r["candidate"]}  ·  当前 B 5′ {r["blocker"]} 3′  ({len(r["blocker"])} nt)  ·  原编辑：{r["operation"]}')
        for key in ('extension_5','extension_3','backend','allow_local_tails','sub_enabled','max_substitutions','max_consecutive_substitutions','ins_enabled','del_enabled','loop_enabled','loop_a_len','loop_b_len','combined'):self.svars[key].set(c.get(key,0 if key=='max_consecutive_substitutions' else self.svars[key].get()))
        for key in ('ins_lengths','del_lengths'):self.svars[key].set(','.join(map(str,c[key])))
        self.svars['substitution_mode'].set('恰好N个' if c.get('substitution_mode')=='exact' else '最多N个')
        self.svars['batch_size'].set(str(min(500,c['max_engine_jobs']) if c['backend'] in ('nupack','vienna') else min(500,c['max_generated'])))
        self.region=set(range(1,len(r['reference_B'])+1));self.update_region();self.details_nb.select(self.studio_tab);self.after_idle(lambda:self.result_pane.sashpos(0,95));self.banner.set('留在结果页：拖选要编辑的B区域，设置编辑类型或延长段，然后直接计算。')
    def studio_values(self,only=False):
        if self.parent_record is None:raise ValueError('请先选中候选并点击优化。')
        c=copy.deepcopy(self.studio_config)
        for k,v in self.svars.items():
            if k=='batch_size':continue
            x=v.get();c[k]=int(x) if k in ('max_substitutions','max_consecutive_substitutions','loop_a_len','loop_b_len') else ('exact' if x=='恰好N个' else 'up_to') if k=='substitution_mode' else x
        c['manual_edits']=''
        if only:
            for k in ('sub_enabled','ins_enabled','del_enabled','loop_enabled','combined'):c[k]=False
        return validate(c)
    def schedule_preview(self):
        if not hasattr(self,'preview_label') or not self.parent_record:return
        if self.preview_after:self.after_cancel(self.preview_after)
        self.preview_after=self.after(180,self.update_preview)
    def update_preview(self):
        self.preview_after=None
        try:
            c=self.studio_values();n,exact=preview(c,self.parent_record,self.region);b=int(self.svars['batch_size'].get());assert 1<=b<=5000
            if c['backend'] in ('vienna','nupack'):b=min(b,c['max_engine_jobs'])
            l=len(self.parent_record['core_B'])+len(c['extension_5'])+len(c['extension_3']);nb=(n+b-1)//b
            self.preview_label.set(f'候选 {n if exact else str(n)+"+"} 条 · 每批最多 {b} · {nb if exact else str(nb)+"+"} 批 · 基准总长 {l} nt'+(' · 当前限制下无新增变体' if n==1 else ''))
        except Exception as e:self.preview_label.set('参数提示：'+str(e))
    def studio_conditions(self):
        if self.parent_record is None:return messagebox.showinfo('提示','先选中候选。')
        d=tk.Toplevel(self);d.title('本轮计算条件 / 判据（不离开结果页）');d.transient(self);d.grab_set();f=ttk.Frame(d,padding=12);f.pack(fill='both',expand=True);c=copy.deepcopy(self.studio_config);vs={}
        fields=[('celsius','温度 °C'),('na_mM','NaCl mM'),('k_mM','KCl mM'),('mg_mM','MgCl₂ mM'),('a_nM','Aptamer nM'),('b_nM','Blocker nM'),('focus_dose',f'关注输入剂量 ({c["target_unit"]})'),('max_blank_pct','背景释放上限 %'),('goal_total_pct','总释放下限 %'),('min_net_pp','净增量下限 pp'),('min_displacement_pct','净置换下限 %'),('spacer_length','Spacer nt'),('max_engine_jobs','完整引擎每批上限')]
        for i,(k,lab) in enumerate(fields):
            v=vs[k]=tk.StringVar(value=str(c[k]));rr=i%7;cl=2*(i//7);ttk.Label(f,text=lab).grid(row=rr,column=cl,sticky='w',padx=5,pady=3);ttk.Entry(f,textvariable=v,width=12).grid(row=rr,column=cl+1,sticky='ew',padx=4)
        for j,(k,lab) in enumerate([('require_guide','要求完整Guide窗口'),('require_full_or_measured','要求完整结构引擎或实测Kd'),('guide_enabled','计算Guide兼容性')]):
            v=vs[k]=tk.BooleanVar(value=c[k]);ttk.Checkbutton(f,text=lab,variable=v).grid(row=7+j,column=0,columnspan=4,sticky='w')
        def save():
            try:
                for k,v in vs.items():c[k]=v.get()
                self.studio_config=validate(c);self.schedule_preview();d.destroy()
            except Exception as e:messagebox.showerror('参数错误',str(e),parent=d)
        ttk.Label(f,text='仅作用于下一轮，旧批次的计算条件不会改变。',foreground=MUTED).grid(row=10,column=0,columnspan=4,sticky='w',pady=4);ttk.Button(f,text='应用到本轮',command=save,style='Primary.TButton').grid(row=11,column=2,columnspan=2,sticky='ew');ttk.Button(f,text='取消',command=d.destroy).grid(row=11,column=0,columnspan=2,sticky='ew')
        if self.english_labels:
            d.title('Conditions and criteria');translate_static(d)
    def start_studio(self,only=False):
        if self.busy:return
        try:
            c=self.studio_values(only);b=int(self.svars['batch_size'].get());plan=BatchPlan(c,'variants',(self.parent_record['start1'],self.parent_record['core_length']),self.parent_record,set() if only else self.region,b)
            n,exact=preview(c,self.parent_record,set() if only else self.region);plan.total=n if exact else None
            if not only and n>100000 and not messagebox.askyesno('候选规模较大',f'候选数 {n:,}'+('' if exact else ' 以上')+'，会逐批处理，可能耗费大量时间和磁盘空间。建议缩小选区。是否继续？'):return
            self.begin_job(plan)
        except Exception as e:messagebox.showerror('本轮设计错误',str(e))
    def run(self,mode,selected=False):
        if self.busy:return
        try:
            c=self.get_config()
            if selected:
                if not self.selected():raise ValueError('先计算参考链，然后在候选页选中候选。')
                self.goto(3);self.adopt();return
            size=min(5000,c['max_generated']);size=min(size,c['max_engine_jobs']) if c['backend'] in ('nupack','vienna') else size
            self.begin_job(BatchPlan(c,mode,batch_size=size))
        except Exception as e:messagebox.showerror('参数错误',str(e))
    def count(self):
        try:
            c=self.get_config();win=self.window
            def work():
                ws=[win] if win else [(s,l) for s in range(c['start_min'],(c['start_max'] or len(c['aptamer']))+1) for l in range(c['length_min'],c['length_max']+1) if s+l-1<=len(c['aptamer'])]
                count=0;cap=100000;exceeded=False
                for s,l in ws:
                    ref=revcomp(c['aptamer'][s-1:s-1+l],c['b_material']);seen=set()
                    for _,spec in edit_specs(ref,c,'variants'):
                        if spec in seen:continue
                        seen.add(spec);count+=1
                        if count>cap:exceeded=True;break
                    if exceeded:break
                batch=min(c['max_generated'],5000,c['max_engine_jobs'] if c['backend'] in ('nupack','vienna') else 5000)
                return f'参考窗口：{len(ws)} 条\n变体（含参考）：{count}{"+（预览达到计数限，实际不截断）" if exceeded else ""} 条\n单批 {batch} 条，可继续计算下一批。\n建议在候选页拖选区域后生成局部变体。'
            self.worker('count',work)
        except Exception as e:messagebox.showerror('参数错误',str(e))
    def begin_job(self,plan):
        self.job_number+=1;j=self.job_number;self.jobs[j]=plan;self.current_job=j;self.run_job(j)
    def run_job(self,j):
        if self.busy:return
        plan=self.jobs[j];self.current_job=j;self.more_button.configure(state='disabled');self.worker('batch:'+str(j),lambda:plan.next(lambda i,n,name:self.queue.put(('progress','batch',(i,n,name)))))
    def next_batch(self):
        if self.busy or self.current_job not in self.jobs:return
        if self.jobs[self.current_job].has_more:self.run_job(self.current_job)
    def add_history(self,j,result):
        p=Path(self.archive_dir.name)/f'run{j:03d}_batch{result["batch"]["number"]:04d}_{len(self.history)+1:04d}.json';p.write_text(json.dumps(result,ensure_ascii=False,allow_nan=False),encoding='utf-8');b=result['batch'];name=f'任务 {j} · 批 {b["number"]} · {"参考" if result["mode"]=="reference" else "错位" if result["mode"]=="offset" else "优化"} · {len(result["candidates"])} 条'
        self.history.append(dict(job=j,path=p,label=name,mode=result['mode']));self.hist_box['values']=[h['label'] for h in self.history];self.hist_box.current(len(self.history)-1);self.current_history=len(self.history)-1;self.show_result(j,result)
    def show_result(self,j,result):
        self.result=result;self.current_job=j;self.scans={};self.selected_id=None;self.filter_var.set('全部候选');self.refresh_table();self.goto(3);b=result['batch'];plan=self.jobs.get(j);has=bool(plan and plan.has_more);self.more_button.configure(state='normal' if has and not self.busy else 'disabled');total=plan.total if plan else b.get('total');processed=plan.processed if plan else b['processed'];self.batch_status.set(f'本任务已计算 {processed}'+(f'/{total}' if total is not None else '')+('，可续算' if has else '，已完成'))
        self.banner.set('当前表格为所选批次；计算条件随批次保存。可在历史中切换，或直接优化任何选中候选。')
    def show_history(self,i):
        if self.busy or not 0<=i<len(self.history):return
        h=self.history[i];self.current_history=i;self.hist_box.current(i);self.show_result(h['job'],json.loads(h['path'].read_text(encoding='utf-8')))
    def back_ref(self):
        if self.busy:return
        for i in range(len(self.history)-1,-1,-1):
            if self.history[i]['mode']=='reference':self.show_history(i);return
        messagebox.showinfo('提示','尚无参考扫描结果')
    def preset(self):
        if self.busy:return
        super().preset();self.reset_studio_parent()
    def load(self):
        if self.busy:return
        before=self.result;super().load()
        if self.result is None:self.reset_studio_parent()
    def reset_studio_parent(self):
        self.parent_record=None;self.studio_config=None;self.region=set();self.parent_label.set('新项目：请先运行参考链扫描。历史仍可从下拉框查看。');self.region_label.set('鼠标拖选碱基');self.preview_label.set('候选数：—');self.paint_bases();self.more_button.configure(state='disabled');self.current_job=None;self.current_history=None;self.hist_var.set('尚未选择批次');self.batch_status.set('')
    def poll(self):
        try:
            while True:
                typ,kind,data=self.queue.get_nowait()
                if typ=='progress':self.progress['value']=100*data[0]/max(data[1],1);self.status.set(f'本批 {data[0]+1}/{data[1]} · {data[2]}');continue
                self.busy=False;self.progress['value']=100 if typ=='done' else 0
                if typ=='error':
                    self.status.set('任务未完成；已保存批次不受影响');self.more_button.configure(state='normal' if self.current_job in self.jobs and self.jobs[self.current_job].has_more else 'disabled');messagebox.showerror('计算提示',data);continue
                if kind.startswith('batch:'):
                    self.add_history(int(kind.split(':')[1]),data);self.status.set('本批完成；可优化选中候选或继续下一批。' if not data['provenance']['external_engine_failed'] else f'注意：{data["provenance"]["external_engine_failed"]} 条外部引擎计算失败；请检查 engine_status / NA。');self.details_nb.select(0);self.after_idle(lambda:self.result_pane.sashpos(0,185))
                elif kind.startswith('update:'):
                    j=int(kind.split(':')[1]);self.add_history(j,data);self.status.set('KdB更新已另存历史；没有覆盖原批次。')
                elif kind=='count':messagebox.showinfo('候选数量',str(data));self.status.set('预览完成')
                elif kind=='export':self.status.set('已导出：'+data);messagebox.showinfo('导出完成',data)
                elif kind.startswith('scan:'):
                    key=kind.split(':',1)[1];self.scans[key]=data;self.put(self.scan_text,json.dumps(data,ensure_ascii=False,indent=2));self.details_nb.select(4);self.status.set('扫描完成')
        except queue.Empty:pass
        self.after(100,self.poll)
    def user_kd(self):
        r=self.selected()
        if not r or self.busy:return
        k=simpledialog.askfloat('候选 KdB','输入KdB (nM)，必须 >0',minvalue=1e-12,parent=self)
        if k is None:return
        source=simpledialog.askstring('来源','注明测量条件/文献/假设',parent=self)
        if not source:return
        measured=messagebox.askyesno('数据性质','该Kd是否为此确切序列和条件下实测？\n是=实测；否=假设。');res=copy.deepcopy(self.result);c=res['config'];rec=kd_record(c,r,k,source);rec['kind']='measured' if measured else 'assumed';c['measured_kdb_rows']=[q for q in c['measured_kdb_rows'] if not(q.get('aptamer')==rec['aptamer'] and q.get('blocker')==rec['blocker'] and q.get('conditions')==rec['conditions'])]+[rec]
        j=self.current_job
        def update():
            res['candidates']=[evaluate(c,q) if q['blocker']==r['blocker'] else q for q in res['candidates']];res['batch']['revision']='KdB update';return attach_provenance(res)
        self.worker('update:'+str(j),update)
    def export_history(self):
        if self.busy or not self.history:return
        f=filedialog.asksaveasfilename(defaultextension='.zip',filetypes=[('ZIP','*.zip')],initialfile='AptCas_1.0_RC1_All_Batches.zip')
        if not f:return
        hist=list(self.history);jobs={j:dict(processed=p.processed,total=p.total,has_more=p.has_more) for j,p in self.jobs.items()}
        def write():
            hashes={}
            with atomic_path(f) as temp, zipfile.ZipFile(temp,'w',zipfile.ZIP_DEFLATED) as z:
                def add(name,data):
                    z.writestr(name,data);hashes[name]=hashlib.sha256(data).hexdigest()
                for h in hist:
                    p=h['path'];raw=p.read_bytes();d=json.loads(raw)
                    add('batches/'+p.name,raw)
                    add('tables/'+p.stem+'.csv',csv_bytes([summary(r) for r in d['candidates']]))
                add('Batch_status.json',json_bytes(jobs))
                add('README.txt',b'All saved batches with parameter snapshots and conditional model results. has_more=true means unfinished. No experimental data. Session iterators cannot be restored after closing. Individual SVG/HTML reports: use Export for a selected batch.\n')
                z.writestr('manifest.json',json_bytes(dict(**environment(),export_type='session_history',sha256=hashes)))
            return f
        self.worker('export',write)

if __name__=='__main__':StudioApp().mainloop()
