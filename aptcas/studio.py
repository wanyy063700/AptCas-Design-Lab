"""Continuous, region-limited design and explicit batches. Model-only; no new affinity assumptions."""
from __future__ import annotations
import copy, itertools, math
from collections import Counter
from .unified import validate, build_design, iter_designs, edit_specs, substitution_count, non_sub_edits, compatible_edits, evaluate, feasibility, capabilities, MODEL_NOTE
from .sequences import apply_edits, revcomp
from .provenance import attach_provenance
from .offset import validate_offset, count_offset, annotate


def selected_positions(start,end,n):
    """Inclusive 1-based reference-B coordinates, either mouse direction."""
    if not 1<=start<=n or not 1<=end<=n:
        raise ValueError('选择区域超出参考链')
    return set(range(min(start,end),max(start,end)+1))


def within_region(spec, region):
    """Every touched reference base must be selected. Insertions only between selected adjacent bases."""
    for op in spec.split(';'):
        if not op:continue
        f=op.split(':'); p=int(f[1]); k=f[0]
        if k=='ins':
            if p not in region or p+1 not in region:return False
        else:
            length=len(f[2]) if k=='sub' else int(f[2])
            if not set(range(p,p+length))<=region:return False
    return True


def parent_context(c,parent,region):
    """Prepare the same permitted original coordinates for preview and generation."""
    ref=parent['reference_B'];n=len(ref);region=set(region)
    start=parent['start1'];length=parent['core_length']
    if not 1<=start<=len(c['aptamer']) or length!=n or revcomp(c['aptamer'][start-1:start-1+length],c['b_material'])!=ref:
        raise ValueError('Parent reference does not match the current aptamer window/material.')
    if not region<=set(range(1,n+1)):raise ValueError('编辑区域越界')
    base='' if parent['operation']=='reference' else parent['operation']
    cc=copy.deepcopy(c);ps=','.join(map(str,sorted(region)))
    for key in ('sub_positions','del_positions','loop_positions'):cc[key]=ps
    gaps=[p for p in sorted(region) if p+1 in region];cc['ins_positions']=','.join(map(str,gaps))
    if not gaps:cc['ins_enabled']=False
    cc['manual_edits']=''
    occupied=set();existing=set()
    for op in base.split(';'):
        if not op:continue
        f=op.split(':');p=int(f[1]);k=f[0]
        if k=='ins':continue
        length=len(f[2]) if k=='sub' else int(f[2]);occupied.update(range(p,p+length))
        if k=='sub':existing.update(i for i,b in enumerate(f[2],p) if b!=ref[i-1])
    avail=region-occupied
    other=[]
    if region:
        for x in non_sub_edits(ref,cc):
            spec=x[1]
            if not within_region(spec,region):continue
            if base:
                try:apply_edits(ref,base+';'+spec,c['b_material'])
                except ValueError:continue
            other.append(x)
    return ref,cc,base,avail,existing,other


def parent_specs(c,parent,region):
    """Start from exact parent edits, then append new, non-conflicting original-coordinate edits."""
    ref,cc,base,avail,existing,other=parent_context(c,parent,region)
    yield parent['edit_type'],base
    if not region:return
    for kind,spec in edit_specs(ref,cc,'variants',avail,existing,other):
        if not spec:continue
        combined=';'.join(x for x in (base,spec) if x)
        # All generated substitutions avoid previously occupied coordinates. Non-substitution
        # edits have been validated individually. Cross-edit conflicts are checked by edit_specs.
        if base and kind=='Combined':
            try:apply_edits(ref,combined,c['b_material'])
            except ValueError:continue
        yield ('Combined' if base else kind),combined


def preview(c,parent,region,limit=50000):
    """Exact fast count for substitutions and single indels, including huge design spaces.

    Mixed families with an inherited edited parent can contain subtle coordinate conflicts;
    their preview retains an explicit lower-bound fallback rather than inventing counts.
    """
    ref,cc,base,avail,existing,other=parent_context(c,parent,region)
    if not region:return 1,True
    n=1+substitution_count(ref,cc,avail,existing)+len(other)
    if not cc['combined']:return n,True
    if base:
        for i,_ in enumerate(parent_specs(c,parent,region),1):
            if i>limit:return max(n,i),False
        return i,True
    # Count mixed candidates by geometry, not by actual substituted/inserted strings.
    shapes=Counter((t,frozenset(cov),gap) for t,_,cov,gap in other if t!='Internal loop design')
    shape_rows=[((t,'',cov,gap),count) for (t,cov,gap),count in shapes.items()]
    for x,count in shape_rows:
        _,_,cov,gap=x;blocked=set(cov)
        if gap is not None:blocked.update((gap,gap+1))
        n+=count*substitution_count(ref,cc,avail-blocked,existing)
    for (x,a),(y,b) in itertools.combinations(shape_rows,2):
        if compatible_edits(x,y):n+=a*b
    return n,True

def iter_parent_designs(c,parent,region):
    for kind,spec in parent_specs(c,parent,region):
        rec=build_design(c,parent['start1'],parent['core_length'],kind,spec)
        if parent.get('offset_note'):
            annotate(c,rec,c['extension_5'],c['extension_3'])
            n5,n3=rec['tail_5_nt'],rec['tail_3_nt'];rec['offset_direction']='both' if n5 and n3 else '5prime' if n5 else '3prime' if n3 else 'none'
        rec['parent_candidate']=parent['candidate'];rec['parent_blocker']=parent['blocker'];rec['selected_reference_B_positions']=sorted(region)
        yield rec


class BatchPlan:
    """A lazy stream with a one-record lookahead; each batch has an independent parameter snapshot."""
    def __init__(self,raw,mode='reference',window=None,parent=None,region=None,batch_size=500):
        # API callers can omit tails to inherit them; explicit empty strings mean remove tails.
        if parent is not None:
            raw=copy.deepcopy(raw)
            for key in ('5','3'):
                raw.setdefault('extension_'+key,parent.get('tail_'+key,''))
        self.c=validate(raw);self.mode=mode;self.window=window;self.parent=copy.deepcopy(parent);self.region=sorted(set(region or []));self.size=int(batch_size)
        if not 1<=self.size<=5000:raise ValueError('单批数量须为1–5000；可继续下一批')
        if self.c['backend'] in ('nupack','vienna'):
            if not capabilities()[self.c['backend']]['installed']:raise ValueError('Selected engine unavailable: '+capabilities()[self.c['backend']]['error'])
            self.size=min(self.size,self.c['max_engine_jobs'])
        if mode=='offset':
            if self.parent is not None:raise ValueError('错位扫描是独立窗口搜索；不继承父链错配。')
            self.c['offset']=validate_offset(self.c)
        self.iterator=iter(iter_parent_designs(self.c,self.parent,self.region) if self.parent else iter_designs(self.c,mode,window));self.pending=None;self.inflight=None;self.has_more=True;self.number=0;self.processed=0;self.total=count_offset(self.c,window) if mode=='offset' else None;self.generation_error=None
        if self.total==0:raise ValueError('没有合法错位窗口，请调整起点和长度')
    def next(self,progress=None):
        if not self.has_more:raise ValueError('该任务所有候选已计算完毕')
        if self.generation_error:raise ValueError(self.generation_error)
        if self.inflight is None:
            chunk=[]
            try:
                if self.pending is not None:chunk.append(self.pending);self.pending=None
                chunk.extend(itertools.islice(self.iterator,self.size-len(chunk)))
                if not chunk:self.has_more=False;raise ValueError('没有合法候选')
                self.pending=next(self.iterator,None)
            except Exception as e:
                self.generation_error='生成失败，任务停止（已完成批次保留）：'+str(e);self.has_more=False;raise ValueError(self.generation_error) from e
            self.inflight=chunk
        chunk=self.inflight
        rows=[]
        for i,r in enumerate(chunk):
            if progress and (i%10==0 or i==len(chunk)-1):progress(i,len(chunk),r['candidate'])
            rows.append(evaluate(self.c,r))
        rows.sort(key=lambda r:(r['overall_status']!='MODEL_CRITERIA_MET_UNVALIDATED',r['checks']['blank']!='PASS',r['focus_net_pp'] is None,-(r['focus_net_pp'] or 0),r['candidate']))
        self.inflight=None;self.has_more=self.pending is not None
        self.number+=1;self.processed+=len(rows)
        if not self.has_more:self.total=self.processed
        c=self.c;f=feasibility(c) if c['model_enabled'] and c['target_kd'] is not None else None
        return attach_provenance(dict(config=copy.deepcopy(c),mode=self.mode,window=self.window,candidates=rows,feasibility=f,engine_availability=capabilities(),disclaimer=MODEL_NOTE,
                    batch=dict(number=self.number,processed=self.processed,size=len(rows),has_more=self.has_more,total=self.total,parent=self.parent['candidate'] if self.parent else None,region=self.region)))
