"""Shared vector scene for Tk Canvas and SVG. Exact sequence indices, not generated art."""
import math,html,json
from .structure import pair_table
RED='#b32632';ORANGE='#c47700';BLUE='#22668a';GREY='#85929c';INK='#263341'


def geometry(analysis,width=1100,height=440):
    nm=analysis['nucleotides'];n=len(nm);pairs=analysis['pairs'];pt=pair_table(analysis['db'])
    inter=[p for p in pairs if p['intermolecular']]
    coords={};chain_count=len(set(x['chain_index'] for x in nm))
    # Ladder layout for an antiparallel duplex; arcs explicitly reveal bulges/internal loops.
    if chain_count==2 and inter:
        anchor=sorted((p['i'],p['j']) for p in inter)
        monotone=all(y[1]<x[1] for x,y in zip(anchor,anchor[1:]))
    else:monotone=False
    if monotone:
        L=sum(x['chain_index']==0 for x in nm)
        apos=[x for x,y in anchor];bpos=[y for x,y in anchor]
        xx=[max(apos[0],n-1-bpos[0])+2.]
        for (i,j),(k,l) in zip(anchor,anchor[1:]):xx.append(xx[-1]+max(k-i,j-l))
        end=xx[-1]+max(L-1-apos[-1],bpos[-1]-L)+2
        scale=(width-100)/max(end,1);ys=[155,285]
        for k,(i,j) in enumerate(anchor):coords[i]=(50+xx[k]*scale,ys[0]);coords[j]=(50+xx[k]*scale,ys[1])
        for chain,idxs in [(0,list(range(L))),(1,list(range(n-1,L-1,-1)))]:
            ordered=[i for i in idxs if i in coords];loc={v:i for i,v in enumerate(idxs)}
            for z,i in enumerate(idxs):
                if i in coords:continue
                left=[q for q in ordered if loc[q]<z];right=[q for q in ordered if loc[q]>z]
                sign=-1 if chain==0 else 1;y=ys[chain]
                if left and right:
                    l=left[-1];r=right[0];f=(z-loc[l])/(loc[r]-loc[l])
                    x=coords[l][0]+f*(coords[r][0]-coords[l][0]);y+=sign*(38+min(45,6*(loc[r]-loc[l]-1)))*math.sin(math.pi*f)
                elif left:x=coords[left[-1]][0]+(z-loc[left[-1]])*scale
                else:x=coords[right[0]][0]-(loc[right[0]]-z)*scale
                coords[i]=(x,y)
    else:
        radius=min(width*.38,height*.36);cx=width/2;cy=height/2+12
        for i in range(n):
            ang=-math.pi/2+2*math.pi*i/max(n,1)
            coords[i]=(cx+radius*math.cos(ang),cy+radius*math.sin(ang))
    colors={i:GREY for i in range(n)}
    for p in pairs:
        color=BLUE if p['kind']=='WC' else ORANGE if p['kind']=='GU' else RED
        colors[p['i']]=colors[p['j']]=color
    for m in analysis['motifs']:
        if m['type'] in ('bulge','internal_loop','hairpin','multibranch','multibranch_or_exterior'):
            for i in m['unpaired_global_1']:colors[i-1]=RED
    nodes=[{**v,'i':i,'x':coords[i][0],'y':coords[i][1],'color':colors[i],
            'label':f"{v['chain']}:{v['local']}"} for i,v in enumerate(nm)]
    backbones=[]
    for i in range(n-1):
        if nm[i]['chain_index']==nm[i+1]['chain_index']:backbones.append((coords[i],coords[i+1]))
    links=[]
    for p in pairs:
        links.append({'p1':coords[p['i']],'p2':coords[p['j']],'kind':p['kind'],'inter':p['intermolecular']})
    return {'width':width,'height':height,'nodes':nodes,'backbones':backbones,'links':links,
            'layout':'duplex_ladder' if monotone else 'circular_connectivity','origin':analysis['origin']}


def svg_structure(analysis,title='Structure',width=1100,height=440):
    g=geometry(analysis,width,height)
    s=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}" role="img">',
       '<rect width="100%" height="100%" fill="white"/>',
       f'<text x="20" y="24" font-size="17" font-family="sans-serif" fill="{INK}">{html.escape(title)}</text>',
       f'<text x="20" y="46" font-size="12" font-family="sans-serif">{html.escape(analysis["origin"])} · not to scale / not 3D</text>']
    for (x,y),(u,v) in g['backbones']:s.append(f'<line x1="{x}" y1="{y}" x2="{u}" y2="{v}" stroke="#c6cdd4" stroke-width="1.4"/>')
    for l in g['links']:
        (x,y),(u,v)=l['p1'],l['p2'];col=ORANGE if l['kind']=='GU' else '#88a8ba'
        if l['inter']:s.append(f'<line x1="{x}" y1="{y+9}" x2="{u}" y2="{v-9}" stroke="{col}" stroke-dasharray="3 3"/>')
        else:s.append(f'<path d="M {x},{y} Q {(x+u)/2},{(y+v)/2-35} {u},{v}" stroke="{col}" fill="none"/>')
    for node in g['nodes']:
        x,y=node['x'],node['y'];pos=node['local'];seq_len=sum(z['chain']==node['chain'] for z in g['nodes'])
        s.append(f'<circle cx="{x}" cy="{y}" r="8" fill="white"/>')
        under=' text-decoration="underline"' if node['color'] in (RED,ORANGE) else ''
        s.append(f'<text x="{x}" y="{y+4}" text-anchor="middle" font-family="monospace" font-size="13" font-weight="bold" fill="{node["color"]}"{under}><title>{node["label"]}</title>{node["base"]}</text>')
        if pos in (1,seq_len) or pos%5==0:
            label=f"{node['chain']} {pos}"+(' 5′' if pos==1 else ' 3′' if pos==seq_len else '')
            s.append(f'<text x="{x}" y="{y+23}" text-anchor="middle" font-size="9" font-family="sans-serif" fill="{GREY}">{label}</text>')
    s.append(f'<text x="20" y="{height-12}" font-size="11" font-family="sans-serif" fill="{INK}">Blue: WC paired · Orange: RNA G–U · Red: internal unpaired / mismatch · Grey: exterior</text></svg>')
    return ''.join(s)


def alignment_html(al):
    cells=al['columns'];lines=[]
    for key,prefix,suffix in [('a',"A 5′ "," 3′"),('marks','     ',''),('b',"B 3′ "," 5′")]:
        s=html.escape(prefix)
        for c in cells:
            k=c['kind'];col=BLUE if k=='WC' else ORANGE if k=='GU' else RED
            val= ('|' if k=='WC' else ':' if k=='GU' else '×' if k=='mismatch' else ' ') if key=='marks' else c[key]
            s+=f'<span style="color:{col};'+('text-decoration:underline;' if k not in ('WC',) else '')+'">'+html.escape(val)+'</span>'
        lines.append(s+html.escape(suffix))
    note='（存在同分比对；不是唯一结构）' if al.get('ambiguous') else ''
    return '<pre class="alignment">'+'\n'.join(lines)+'</pre><p class="muted">Gapped alignment / design hypothesis '+note+'</p>'


def json_html(obj):return '<pre>'+html.escape(json.dumps(obj,ensure_ascii=False,indent=2,default=str))+'</pre>'
