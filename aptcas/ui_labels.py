"""Opt-in English static-control preview. Internal Chinese option values remain unchanged.
This is intentionally not advertised as complete localization.
"""
from tkinter import ttk

LABELS = {
    '旧版工具':'Legacy tools','引擎状态':'Engines','载入配置':'Load config','保存配置':'Save config',
    '   通用适配体设计  /  MODEL ONLY':'   Aptamer design / MODEL ONLY',
    '1  项目 / 靶标':'1 Project / target','2  序列 / 变体':'2 Design / variants','3  条件 / 判据':'3 Conditions / criteria',
    '4 候选 / 连续优化':'4 Candidates / refinement','5  导出 / 说明':'5 Export / help',
    '适配体与项目':'Aptamer and project','靶标与SOP浓度口径':'Target and assay volumes','项目预设':'Preset','载入所选预设（重置参数）':'Load preset (reset)',
    '项目 / Aptamer名称':'Project / aptamer name','Aptamer材料':'Aptamer material','Blocker材料':'Blocker material','Aptamer序列 5′→3′（支持FASTA）':'Aptamer sequence 5′→3′ (FASTA)',
    '靶标名称':'Target name','靶标类型':'Target type','Kd与剂量共用单位':'Target Kd / dose unit','靶标 Kd（可空）':'Target Kd (optional)',
    'Kd文献或假设来源（有Kd时必填）':'Kd source / assumption (required with Kd)','样本输入 μL':'Sample volume μL','识别阶段总体积 μL':'Recognition volume μL','Cas阶段总体积 μL':'Cas-stage volume μL','关注输入浓度':'Focus input concentration','输入剂量列表（逗号分隔）':'Input doses (comma separated)','启用1:1互斥竞争平衡计算':'Enable exclusive 1:1 equilibrium','下一步：序列 / 变体 →':'Next: design / variants →',
    'A. 参考链窗口与延长区':'A. Reference window and tails','B. 自动结构变体（基于未编辑REF）':'B. Variants (original REF coordinates)',
    'A窗口起点下限（1起）':'A start min (1-based)','A窗口起点上限（0=全长）':'A start max (0=all)','最短互补区 nt':'Min core nt','最长互补区 nt':'Max core nt','5′延长序列（可空）':'5′ tail (optional)','3′延长序列（可空）':'3′ tail (optional)','手动编辑（仅单一选定窗口）':'Manual edits (single window)',
    '错配：逐位尝试其他3种碱基':'Mismatch (three alternatives per site)','允许错配位点（空=全部；-1末位）':'Sites (empty=all; -1=last)','错配数量模式':'Substitution count mode','本轮错配数 N（1–300）':'New substitutions N (1–300)','连续替换位点上限（0=不限）':'Max consecutive substitutions (0=all)','插入：逐间隙枚举所有碱基组合':'Enumerate insertions at gaps','在原B第p位之后（空=内部间隙）':'After original B position (empty=internal)','插入长度 nt（1–3，可多值）':'Insertion length nt (1–3)','删除：逐一删除指定长度':'Enumerate deletions','删除起始位点（空=全部）':'Deletion starts (empty=all)','删除长度 nt（1–3，可多值）':'Deletion length nt (1–3)','内环设计：内部片段替换':'Internal loop replacement','内部环起点（空=全部内部位点）':'Loop starts (empty=internal)','A侧未配对长度 nt':'A-side unpaired nt','B侧未配对长度 nt':'B-side unpaired nt','组合两种不同编辑（不重叠，最多两项）':'Combine two non-overlapping edit types',
    '扫描参考链（使用第3页条件）':'Scan reference','选定窗口生成变体':'Refine selection','全范围变体':'All-window variants','预览候选数量':'Preview count','设置计算条件 →':'Conditions →','错位互补设计 · 固定Blocker总长':'Offset design · fixed blocker length',
    '热力学与反应条件':'Thermodynamics and assay conditions','逐项判定（阈值均可更改）':'Screening criteria (editable)','计算引擎':'Backend','有延长区时允许用局部Kd作参考（忽略尾巴）':'Allow local Kd with tails ignored','温度 °C':'Temperature °C','NaCl mM（识别阶段）':'NaCl mM (recognition)','Aptamer总浓度 nM':'Total aptamer nM','Blocker总浓度 nM':'Total blocker nM','初次扫描单批数量（最多5000）':'Initial batch size (max 5000)','完整引擎单批调用上限':'External jobs per batch','盐扫描 mM':'Salt scan mM','靶标Kd敏感性（同单位）':'Target Kd sensitivity','背景释放率上限 %':'Max blank free blocker %','总释放率下限 %':'Min total free blocker %','净增量下限 pp':'Min net increase pp','净置换效率下限 %':'Min displacement %','综合评价要求完整引擎或用户实测Kd':'Require full engine or measured Kd','综合评价要求完整Guide窗口':'Require compatible guide window','计算Guide序列兼容性':'Evaluate guide compatibility','Cas配置（Blocker为单链激活子）':'Cas profile (ss activator)','Spacer长度 nt':'Spacer nt','设计未配对nt上限（可空）':'Max designed unpaired nt (optional)','计算目标可行性 / 预览':'Preview feasibility','运行参考链扫描':'Scan reference','运行选定窗口变体':'Refine selection','返回序列设计':'Back to design',
    '计算历史':'History','继续下一批':'Next batch','导出全部历史':'Export history','错位设计':'Offset design','优化选中候选 →':'Refine selection →','返回参考结果':'Reference results','输入候选KdB':'Enter KdB','复制Blocker':'Copy blocker','复制crRNA':'Copy crRNA','盐扫描':'Salt scan','温度扫描':'Temperature','Kd敏感性':'Kd sensitivity','逐项评价':'Criteria','释放剂量曲线':'Dose response','结构 / 配对':'Structure','核酸序列 / crRNA':'Sequences / crRNA','盐 / 温度 / Kd扫描':'Scans','连续优化 · 拖选区域':'Refinement · select region','背景 / 总释放':'Blank / total free',
    '候选 ID':'Candidate ID','结构类型':'Design type','窗口 nt':'Core nt','总 nt':'Total nt','局部Tm °C':'Local Tm °C','背景 %':'Blank %','总释放 %':'Total free %','净增量 pp':'Net pp','净置换 %':'Displacement %','Guide数':'Guides','综合评价':'Status','判定项':'Criterion','计算值':'Value','设定要求':'Threshold','结论':'State',
    '全选':'Select all','清空':'Clear','在选区内自动编辑':'Edit selected region','延长区与本轮计算':'Tails and computation','错配（每位其他3种碱基）':'Mismatch (3 alternatives/site)','插入（选区内间隙）':'Insertion (selected gaps)','删除（整个片段在选区内）':'Deletion (within selection)','内环（A/B未配对长度）':'Loop (unpaired A/B length)','组合两种新编辑（不冲突）':'Combine two new edits','5′延长序列':'5′ tail','3′延长序列':'3′ tail','允许局部Kd参考（忽略尾巴，非完整结构）':'Allow local Kd (tails ignored)','单批数量（1–5000）':'Batch size (1–5000)','本轮条件 / 判据':'Conditions / criteria','仅延长 / 重算选中链':'Recompute / tails only','生成并计算第一批':'Run first batch',
    '导出计算报告':'Export calculation report','温度扫描 / 其他':'Temperature and other scans','导出结构和曲线前N候选':'Plot top N candidates','导出完整补充材料 ZIP':'Export full report ZIP','保存选中候选计算 JSON':'Export selected JSON','温度起点 °C':'Start temperature °C','温度终点 °C':'End temperature °C','扫描点数':'Scan points','结果为模型计算，不是实验数据  ':'Model outputs, not experimental data',
    '固定总长度 · 连续完美互补核心 · 自动分配悬垂':'Fixed length · exact complementary core · tail allocation','Blocker总长度 nt':'Total blocker nt','悬垂方向':'Tail direction','最短完美互补 bp':'Min perfect core bp','最长完美互补 bp':'Max perfect core bp','A起点下限（1起）':'A start min (1-based)','A起点上限（0=全长）':'A start max (0=all)','5′尾模板（重复/截取）':'5′ tail motif','3′尾模板（重复/截取）':'3′ tail motif','每批候选数':'Candidates per batch','背景上限 %':'Max blank %','总释放目标 %':'Total free goal %','允许忽略尾巴的局部Kd参考（非完整模型）':'Allow local Kd (tails ignored)','取消':'Cancel','应用到本轮':'Apply to next run','背景释放上限 %':'Max blank %','总释放下限 %':'Min total free %','净置换下限 %':'Min displacement %','完整引擎每批上限':'External jobs per batch','要求完整Guide窗口':'Require guide window','要求完整结构引擎或实测Kd':'Require full engine or measured Kd','计算Guide兼容性':'Evaluate guide compatibility',
}

LABELS.update({
    '独立设置完美互补长度、位置和悬垂方向；无需先做错配。':'Set core length, position and tail direction independently.',
    '每个窗口重新设计反向互补核心；不直接平移旧序列。尾模板按5′→3′重复后截取；不保证真实不配对。':'Each window receives a new reverse-complement core. Tail motifs repeat and are truncated in 5′→3′ order; actual unpaired structure is not guaranteed.',
    '未勾选时，有尾链的局部Kd不会用于释放计算；可用完整引擎或实测Kd。Cas暴露仍为序列检查。':'Without opt-in, local Kd is not used for tailed designs. Use a full engine or measured Kd. Cas exposure remains a sequence check.',
    '初次扫描与全范围变体可分批计算。建议在第4页选中候选后用鼠标拖选编辑区域，避免无意义的组合。':'Reference and variant scans can run in batches. Select a candidate and drag across the intended edit region on page 4.',
    '5′端 / 3′端分别':'Each end separately',
})

def text(value):
    if value in LABELS:return LABELS[value]
    if value.startswith('关注输入剂量'):return value.replace('关注输入剂量','Focus input dose')
    return value


def translate_static(widget):
    if isinstance(widget,(ttk.Label,ttk.LabelFrame,ttk.Button,ttk.Checkbutton)):
        value=widget.cget('text')
        if value:widget.configure(text=text(value))
    if isinstance(widget,ttk.Notebook):
        for tab in widget.tabs():widget.tab(tab,text=text(widget.tab(tab,'text')))
    if isinstance(widget,ttk.Treeview):
        for col in widget['columns']:widget.heading(col,text=text(widget.heading(col,'text')))
    for child in widget.winfo_children():translate_static(child)
