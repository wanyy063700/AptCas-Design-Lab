"""Non-pseudoknotted secondary-structure parsing and explicit motif annotation."""
from .sequences import pairing


def normalized_db(db, lengths):
    db=''.join(db.split()).replace('+','&')
    if any(c not in '.()&' for c in db):
        raise ValueError('结构仅接受 . ( ) 与链分隔符 & / +；不支持假结或G四链体符号。')
    if '&' in db:
        if [len(s) for s in db.split('&')]!=list(lengths):
            raise ValueError('dot-bracket各链长度或分隔位置与序列不一致。')
    else:
        if len(db)!=sum(lengths): raise ValueError('结构长度与序列不一致。')
        ends=[];p=0
        for n in lengths: ends.append(db[p:p+n]);p+=n
        db='&'.join(ends)
    pair_table(db) # balanced check
    return db


def pair_table(db):
    stack=[]; pt=[]
    for ch in db.replace('+','&'):
        if ch=='&': continue
        i=len(pt);pt.append(-1)
        if ch=='(': stack.append(i)
        elif ch==')':
            if not stack: raise ValueError('结构括号不平衡。')
            j=stack.pop();pt[i]=j;pt[j]=i
        elif ch!='.': raise ValueError('非法dot-bracket符号。')
    if stack: raise ValueError('结构括号不平衡。')
    return pt


def nucleotide_map(seqs, names=None):
    names=names or ['A','B','I'][:len(seqs)]
    return [{'chain':names[k],'local':i+1,'base':b,'chain_index':k} for k,s in enumerate(seqs) for i,b in enumerate(s)]


def analyze_structure(seqs, materials, db, origin='USER_SPECIFIED'):
    db=normalized_db(db,[len(s) for s in seqs]);pt=pair_table(db)
    nm=nucleotide_map(seqs); offsets=[];q=0
    for s in seqs[:-1]: q+=len(s);offsets.append(q)
    def has_break(lo,hi): return any(lo < cut <= hi for cut in offsets)
    motifs=[]; paired=[]; parents={}; stack=[]
    for i,j in enumerate(pt):
        if j>i:
            parents[i]=stack[-1] if stack else None;stack.append(i)
        elif j>=0:
            if stack: stack.pop()
    children={i:[] for i,j in enumerate(pt) if j>i}
    for i,parent in parents.items():
        if parent is not None: children[parent].append(i)
    def add(kind, indices, closing=None, sizes=None):
        motifs.append({'type':kind,'unpaired_global_1':[i+1 for i in indices],
                       'n_unpaired':len(indices),'size_left':sizes[0] if sizes else None,
                       'size_right':sizes[1] if sizes else None,
                       'positions':[f"{nm[i]['chain']}:{nm[i]['local']}" for i in indices],
                       'closing_pair': [closing[0]+1,closing[1]+1] if closing else None})
    enclosed=set()
    for i,j in enumerate(pt):
        if j<=i: continue
        kind=pairing(nm[i]['base'],nm[j]['base'],materials[nm[i]['chain_index']],materials[nm[j]['chain_index']])
        paired.append({'i':i,'j':j,'kind':kind,'intermolecular':nm[i]['chain_index']!=nm[j]['chain_index']})
        kids=children[i]
        if not kids:
            inds=list(range(i+1,j))
            if has_break(i,j): add('duplex_terminal_unpaired',inds,(i,j))
            else: add('hairpin',inds,(i,j))
            enclosed.update(inds)
        elif len(kids)==1:
            k=kids[0];l=pt[k]
            left=list(range(i+1,k));right=list(range(l+1,j));inds=left+right
            if has_break(i,k) or has_break(l,j): typ='exterior_junction'
            elif not inds: typ='stack'
            elif not left or not right: typ='bulge'
            else: typ='internal_loop'
            add(typ,inds,(i,j),(len(left),len(right)));enclosed.update(inds)
        else:
            inds=[];cur=i+1
            for k in kids: inds.extend(range(cur,k));cur=pt[k]+1
            inds.extend(range(cur,j));enclosed.update(inds)
            add('multibranch_or_exterior' if any(has_break(x,x+1) for x in [i]+inds) else 'multibranch',inds,(i,j))
    # Collect exterior single-stranded runs separately for each chain.
    external=[i for i,p in enumerate(pt) if p==-1 and i not in enclosed]
    runs=[]
    for i in external:
        if not runs or i!=runs[-1][-1]+1 or nm[i]['chain_index']!=nm[runs[-1][-1]]['chain_index']:
            runs.append([i])
        else:runs[-1].append(i)
    for r in runs:add('exterior_unpaired',r)
    counts={t:sum(x['type']==t for x in motifs) for t in ('bulge','internal_loop','hairpin','multibranch','exterior_unpaired')}
    return {'db':db,'origin':origin,'pairs':paired,'motifs':motifs,'counts':counts,
            'nucleotides':nm,'noncanonical_pairs':[p for p in paired if p['kind']=='mismatch']}


def compare_structures(designed, predicted):
    a={(p['i'],p['j']) for p in designed['pairs']};b={(p['i'],p['j']) for p in predicted['pairs']}
    return {'designed_pairs':len(a),'predicted_pairs':len(b),'pairs_in_common':len(a&b),
            'designed_pair_retention':len(a&b)/len(a) if a else None,
            'symmetric_pair_difference':len(a^b),
            'note':'Topology comparison with ONE predicted MFE structure; not an ensemble occupancy.'}
