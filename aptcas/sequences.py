"""Sequence edits and gapped alignment. Alignment scores are NOT free energies."""
from dataclasses import dataclass, asdict
import re
from Bio.Align import PairwiseAligner


def clean_sequence(text, material='DNA'):
    material = material.upper()
    if material not in ('DNA', 'RNA'):
        raise ValueError('材料只支持未修饰 DNA 或 RNA。')
    lines = str(text).strip().splitlines()
    if sum(x.lstrip().startswith('>') for x in lines) > 1:
        raise ValueError('每个输入只接受一条 FASTA。')
    seq = ''.join(x for x in lines if not x.lstrip().startswith('>'))
    seq = re.sub(r'\s+', '', seq).upper()
    alphabet = 'ACGT' if material == 'DNA' else 'ACGU'
    if not seq or any(x not in alphabet for x in seq):
        raise ValueError(f'{material} 序列只能含 {alphabet}；不自动转换 T/U 或删除修饰、gap。')
    if len(seq) > 300:
        raise ValueError('交互版本每条链最多300 nt；请缩小区域。')
    return seq


def complement(seq, output_material='DNA'):
    # Cross-material conversion is explicit; this does not transfer aptamer affinity.
    table = {'A': 'T' if output_material == 'DNA' else 'U', 'T': 'A', 'U': 'A', 'C':'G','G':'C'}
    return ''.join(table[c] for c in seq)


def revcomp(seq, output_material='DNA'):
    return complement(seq[::-1], output_material)


def pairing(a, b, ma='DNA', mb='DNA'):
    if (a,b) in {('A','T'),('T','A'),('A','U'),('U','A'),('C','G'),('G','C')}:
        return 'WC'
    if ma == mb == 'RNA' and (a,b) in {('G','U'),('U','G')}:
        return 'GU'
    return 'mismatch'


@dataclass
class Variant:
    name: str
    sequence: str
    operation: str
    reference_map: list  # new B 5'-based index -> original reference index (0-based), None for insertion


def apply_edits(ref, specification, material='DNA', name='variant'):
    """Edits all use ORIGINAL B 5' coordinates. sub:pos:seq;ins:after:seq;del:pos:count.
    replace:pos:count:seq is explicit delete+insert; overlaps are rejected.
    ins:0 inserts before base1. No sequential coordinate shifting.
    """
    ref = clean_sequence(ref, material)
    n = len(ref)
    substitutions, deletions, insertions = {}, set(), {}
    touched = set()
    for token in filter(None, (t.strip() for t in specification.split(';'))):
        f = token.split(':'); op = f[0].lower()
        if op not in {'sub','ins','del','replace'}:
            raise ValueError(f'未知编辑 {op}，用 sub/ins/del/replace。')
        if len(f) != (4 if op == 'replace' else 3):
            raise ValueError(f'编辑格式错误: {token}')
        pos = int(f[1])
        if op == 'ins':
            if not 0 <= pos <= n: raise ValueError('ins位置为0..B长度（在该碱基之后插入）。')
            if pos in insertions: raise ValueError('同一插入位点重复；请合并插入序列。')
            insertions[pos] = clean_sequence(f[2], material)
        else:
            if op == 'sub':
                seq = clean_sequence(f[2], material); length = len(seq)
            else:
                length = int(f[2]); seq = clean_sequence(f[3],material) if op=='replace' else ''
            if length < 1 or not 1 <= pos <= n or pos+length-1 > n:
                raise ValueError(f'编辑越界: {token}')
            indices = set(range(pos-1,pos-1+length))
            if touched & indices: raise ValueError('多个编辑覆盖相同的原始B位置。')
            touched |= indices
            if op == 'sub':
                for i,c in enumerate(seq,pos-1): substitutions[i]=c
            else:
                deletions |= indices
                if op == 'replace':
                    if pos-1 in insertions: raise ValueError('replace与插入冲突。')
                    insertions[pos-1] = seq
    # Insertion anchored strictly inside a deleted block is ambiguous.
    for after in insertions:
        if after>0 and after<n and after-1 in deletions and after in deletions:
            raise ValueError('插入位置处于被删除区域内部；请使用一次replace操作。')
    out, mapping = [], []
    for gap in range(n+1):
        if gap in insertions:
            out.extend(insertions[gap]); mapping.extend([None]*len(insertions[gap]))
        if gap<n and gap not in deletions:
            out.append(substitutions.get(gap,ref[gap])); mapping.append(gap)
    return Variant(name, clean_sequence(''.join(out),material), specification, mapping)


def variants_from_lines(ref, text, material='DNA', max_variants=40):
    out = [Variant('REF',ref,'reference',list(range(len(ref))))]
    used = {'REF'}
    for row in str(text).splitlines():
        row = row.strip()
        if not row or row.startswith('#'): continue
        if '|' not in row: raise ValueError('每行格式：名称 | sub:位置:碱基;ins:位置:序列')
        name, spec = map(str.strip,row.split('|',1))
        if not re.fullmatch(r'[\w.-]{1,60}',name) or name in used:
            raise ValueError(f'候选名称需唯一且只含字母数字中文_.-：{name}')
        used.add(name)
        out.append(apply_edits(ref,spec,material,name))
        if len(out)>max_variants: raise ValueError(f'候选最多{max_variants}条。')
    return out


def scan_edits(ref, positions, kind, length=1, inserted='TT', material='DNA'):
    """Generate a batch text, not combinatorially enumerate every insertion string."""
    letters = 'ACGT' if material=='DNA' else 'ACGU'
    rows=[]
    for p in positions:
        p=int(p)
        if kind=='sub':
            if not 1<=p<=len(ref): raise ValueError('替换位置越界')
            for c in letters:
                if c!=ref[p-1]: rows.append(f'S{p}{c} | sub:{p}:{c}')
        elif kind=='ins': rows.append(f'I{p}_{inserted} | ins:{p}:{inserted}')
        elif kind=='del': rows.append(f'D{p}_{length} | del:{p}:{length}')
        else: raise ValueError('扫描仅支持sub/ins/del')
    return '\n'.join(rows)


def align_to_window(a, b, start1, length, ma='DNA', mb='DNA'):
    """One deterministic optimal global alignment of expected B vs supplied B.
    The chosen window is fixed; equal-score alternatives are flagged.
    Outputs full-A indices, B indices, actual letters in antiparallel display.
    """
    if not 1 <= start1 <= len(a) or not 1<=length<=len(a)-start1+1:
        raise ValueError('A结合窗口越界')
    window=a[start1-1:start1-1+length]
    expected=revcomp(window,mb)
    al=PairwiseAligner(); al.mode='global'
    al.match_score=3; al.mismatch_score=-2; al.open_gap_score=-4; al.extend_gap_score=-1
    alignments=al.align(expected,b)
    best=alignments[0]
    try: ambiguous=len(alignments)>1
    except OverflowError: ambiguous=True
    coords=best.coordinates
    columns=[]
    for k in range(coords.shape[1]-1):
        i,j=map(int,coords[:,k]); ie,je=map(int,coords[:,k+1])
        if ie>i and je>j:
            for z in range(ie-i): columns.append((i+z,j+z))
        elif ie>i:
            columns.extend((v,None) for v in range(i,ie))
        else: columns.extend((None,v) for v in range(j,je))
    out=[]
    for i,j in columns[::-1]:
        ai = start1-1+length-1-i if i is not None else None
        x=a[ai] if ai is not None else '-'; y=b[j] if j is not None else '-'
        t='gap_A' if ai is None else 'gap_B' if j is None else pairing(x,y,ma,mb)
        out.append({'ai':ai,'bi':j,'a':x,'b':y,'kind':t})
    return {'columns':out,'score_nonphysical':float(best.score),'ambiguous':ambiguous,
            'expected_B':expected,'note':'ALIGNMENT_HYPOTHESIS_NOT_STRUCTURE_PREDICTION'}


def alignment_to_db(a,b,alignment,allow_gu=True):
    chars=['.']*(len(a)+len(b)); conflicts=[]
    for c in alignment['columns']:
        if c['kind']=='WC' or (allow_gu and c['kind']=='GU'):
            chars[c['ai']]='('; chars[len(a)+c['bi']]=')'
        elif c['kind']=='mismatch': conflicts.append(c)
    return ''.join(chars[:len(a)])+'&'+''.join(chars[len(a):])


def alignment_text(al):
    c=al['columns']
    return 'A 5\' '+''.join(x['a'] for x in c)+" 3'\n     "+''.join('|' if x['kind']=='WC' else ':' if x['kind']=='GU' else '×' if x['kind']=='mismatch' else ' ' for x in c)+"\nB 3' "+''.join(x['b'] for x in c)+" 5'"

# For generated variants, retain exact edit coordinates.
def alignment_from_reference_map(a, ref, variant, start1, ma='DNA', mb='DNA'):
    mapping=variant.reference_map;n=len(ref)
    # Locate inserted runs between original coordinates. Generated edits, not unconstrained alignment.
    by_old={old:new for new,old in enumerate(mapping) if old is not None}
    inserts={};last=-1
    for j,old in enumerate(mapping):
        if old is not None:last=old
        else:inserts.setdefault(last+1,[]).append(j)
    # For a replacement, unmapped bases are placed before the next surviving original position.
    # This projection preserves edits but is a design hypothesis, not an alignment optimum.
    bforward=[]
    for gap in range(n+1):
        for j in inserts.get(gap,[]):bforward.append((None,j))
        if gap<n:bforward.append((gap,by_old.get(gap)))
    out=[]
    for old,j in bforward[::-1]:
        ai=start1-1+n-1-old if old is not None else None
        x=a[ai] if ai is not None else '-';y=variant.sequence[j] if j is not None else '-'
        kind='gap_A' if ai is None else 'gap_B' if j is None else pairing(x,y,ma,mb)
        out.append({'ai':ai,'bi':j,'a':x,'b':y,'kind':kind})
    return {'columns':out,'score_nonphysical':None,'ambiguous':False,'expected_B':ref,
            'note':'EDIT_COORDINATE_HYPOTHESIS_NOT_STRUCTURE_PREDICTION'}
