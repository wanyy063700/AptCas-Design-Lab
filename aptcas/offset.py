"""Fixed-total-length partial complement designs (not a ligand-binding predictor).

Each record specifies an exact contiguous Watson-Crick core plus 5'/3' tails.
Tails are deterministic user templates, not guaranteed to remain unpaired.
All coordinates are 1-based in the aptamer's 5'->3' direction.
"""
from __future__ import annotations
from .sequences import clean_sequence, revcomp
from .small_molecule import ints

DIRECTIONS=('5prime','3prime','ends','all_splits')
DEFAULT_OFFSET=dict(total_length=24,core_min=8,core_max=24,start_min=1,start_max=0,
                    direction='ends',motif_5='',motif_3='')

def validate_offset(c):
    raw=c.get('offset',{})
    if not isinstance(raw,dict):raise ValueError('错位设计参数必须为对象')
    o={**DEFAULT_OFFSET,**raw};n=len(c['aptamer']);mb=c['b_material']
    o['total_length']=ints(o['total_length'],'Blocker总长',4,300)
    o['core_min']=ints(o['core_min'],'最短完美互补',4,min(n,o['total_length']))
    o['core_max']=ints(o['core_max'],'最长完美互补',o['core_min'],min(n,o['total_length']))
    o['start_min']=ints(o['start_min'],'A起点下限',1,n)
    o['start_max']=ints(o['start_max'],'A起点上限',0,n)
    if o['start_max'] and o['start_max']<o['start_min']:raise ValueError('A起点范围错误')
    if o['direction'] not in DIRECTIONS:raise ValueError('未知悬垂方向')
    for k in ('motif_5','motif_3'):
        o[k]=clean_sequence(o[k],mb) if str(o[k]).strip() else ('T' if mb=='DNA' else 'U')
    return o

def splits(n,direction):
    if n==0:yield (0,0);return
    if direction in ('5prime','ends'):yield (n,0)
    if direction in ('3prime','ends'):yield (0,n)
    if direction=='all_splits':
        for i in range(n+1):yield (i,n-i)

def geometry(c,window=None):
    o=validate_offset(c);n=len(c['aptamer']);total=o['total_length']
    windows=[tuple(window)] if window else ((s,l) for s in range(o['start_min'],(o['start_max'] or n)+1) for l in range(o['core_min'],o['core_max']+1) if s+l-1<=n)
    for s,l in windows:
        if not (1<=s<=n and 4<=l<=min(n-s+1,total)):raise ValueError('错位互补窗口越界')
        for n5,n3 in splits(total-l,o['direction']):yield s,l,n5,n3

def count_offset(c,window=None):
    # Counts geometries, not unique sequences; no candidate construction or thermodynamics.
    o=validate_offset(c);n=len(c['aptamer']);total=o['total_length']
    if window:return sum(1 for _ in geometry(c,window))
    count=0
    for l in range(o['core_min'],o['core_max']+1):
        w=max(0,min(o['start_max'] or n,n-l+1)-o['start_min']+1)
        count+=w*(1 if total==l else total-l+1 if o['direction']=='all_splits' else 2 if o['direction']=='ends' else 1)
    return count

def fill(motif,n):return (motif*((n+len(motif)-1)//len(motif)))[:n]

def longest_common_run(x,y):
    """Longest exact contiguous common substring, not an energy or fold prediction."""
    prev=[0]*(len(y)+1);best=0
    for a in x:
        cur=[0]
        for j,b in enumerate(y):
            v=prev[j]+1 if a==b else 0;cur.append(v);best=max(best,v)
        prev=cur
    return best

def annotate(c,r,e5,e3):
    """Record actual tails and potential unintended WC runs (including alternative registers)."""
    a=c['aptamer'];b=r['blocker'];core=r['core_B'];ref=revcomp(a,c['b_material']);l=r['core_length']
    # In B 5' coordinates, the intended core begins at len(e5), and in rc(A)
    # at len(A)-end1. Extend in either direction only when the adjacent base matches.
    j=len(e5);k=len(a)-r['end1'];left=right=0
    if core==r['reference_B']:
        while j-left-1>=0 and k-left-1>=0 and b[j-left-1]==ref[k-left-1]:left+=1
        while j+l+right<len(b) and k+l+right<len(ref) and b[j+l+right]==ref[k+l+right]:right+=1
    else:left=right=None
    r.update(tail_5=e5,tail_3=e3,tail_5_nt=len(e5),tail_3_nt=len(e3),
             designed_wc_bp=sum(q['kind']=='WC' for q in r['alignment']['columns']),
             offset_register_extra_wc_bp=None if left is None else left+right,
             offset_longest_wc_run_bp=longest_common_run(b,ref),
             offset_tail_longest_wc_run_bp=max(longest_common_run(e5,ref),longest_common_run(e3,ref)),
             offset_note='Designed core/tails only; exact WC runs are sequence diagnostics, not actual binding or accessibility. Tails may pair or fold.')
    return r

def iter_offset(c,window=None):
    from .unified import build_design
    o=validate_offset(c)
    for s,l,n5,n3 in geometry(c,window):
        e5=fill(o['motif_5'],n5);e3=fill(o['motif_3'],n3)
        cc={**c,'extension_5':e5,'extension_3':e3}
        r=build_design(cc,s,l,'Offset','')
        r['candidate']=f'O{s:03d}_L{l:03d}_B{o["total_length"]:03d}_T5{n5:03d}'
        r['offset_direction']='none' if n5==n3==0 else 'both' if n5 and n3 else '5prime' if n5 else '3prime'
        yield annotate(c,r,e5,e3)
