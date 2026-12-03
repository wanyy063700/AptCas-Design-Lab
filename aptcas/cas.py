"""Sequence compatibility only; no RNP activity score inferred from free-duplex energies."""
import re
from .sequences import clean_sequence, revcomp, align_to_window
PROFILES={
 'LbCas12a':{'length':20,'range':(18,24),'inputs':('ssDNA','dsDNA'),'reporter':'ssDNA','pam':'TTTV',
 'template':'UAAUUUCUACUAAGUGUAGAU{spacer}','source':'https://www.neb.com/en-us/faqs/how-do-i-design-a-guide-rna-for-use-with-engen-lba-cas12a'},
 'AsCas12a':{'length':20,'range':(20,24),'inputs':('ssDNA','dsDNA'),'reporter':'ssDNA','pam':'TTTV',
 'template':'UAAUUUCUACUCUUGUAGAU{spacer}','source':'https://pmc.ncbi.nlm.nih.gov/articles/PMC12044220/'},
 'AacCas12b':{'length':20,'range':(20,20),'inputs':('ssDNA','dsDNA'),'reporter':'ssDNA','pam':'TTN',
 'template':'GUCUAGAGGACAGAAUUUUUCAACGGGUGUGCCAAUGGCCACUUUCCAGGUGGCAAAGCCCGUUGAGCUUCUCAAAUCUGAGAAGUGGCAC{spacer}',
 'source':'https://www.tolobio.com/product_details/32116_AacCas12b_(C2c1)_Nuclease.html'},
 'LwaCas13a':{'length':28,'range':(28,28),'inputs':('ssRNA',),'reporter':'ssRNA','pam':None,
 'template':'GAUUUAGACUACCCCAAAAACGAAGGGGACUAAAAC{spacer}','source':'https://pmc.ncbi.nlm.nih.gov/articles/PMC11281484/'},
}


def guide_design(activator,material,profile='LbCas12a',input_type='ssDNA',reporter='ssDNA',
                 length=20,start1=1,mode='redesign',fixed_spacer='',template='',target_length=None):
    if profile not in PROFILES:raise ValueError('不支持的Cas配置')
    p=PROFILES[profile];s=clean_sequence(activator,material)
    if input_type not in p['inputs']:raise ValueError('Activator类型与所选常规Cas配置不符。')
    if (material=='RNA')!=(input_type=='ssRNA'):raise ValueError('序列材料与Activator类型不符。')
    if reporter!=p['reporter']:raise ValueError('Reporter类型与Cas配置不符。')
    if not p['range'][0]<=length<=p['range'][1]:raise ValueError('spacer长度不在此具体配置的范围内。')
    tmpl=template.strip() or p['template']
    if tmpl.count('{spacer}')!=1:raise ValueError('Guide模板必须有一个{spacer}。')
    clean_sequence(tmpl.replace('{spacer}','A'),'RNA')
    rows=[]
    if input_type=='dsDNA':
        # input is a reference strand; for each non-target strand, spacer matches its protospacer,
        # and pairs antiparallel to the opposite strand. PAM never included in spacer.
        pattern=p['pam'].replace('V','[ACG]').replace('N','[ACGT]')
        for strand,nts in [('+',s),('-',revcomp(s))]:
            for i in range(len(s)-length-len(p['pam'])+1):
                pam=nts[i:i+len(p['pam'])]
                if not re.fullmatch(pattern,pam):continue
                proto=nts[i+len(p['pam']):i+len(p['pam'])+length]
                rows.append((proto.replace('T','U'),revcomp(proto),'DNA',strand,i+1,pam))
        if mode=='fixed':
            fx=clean_sequence(fixed_spacer,'RNA')
            rows=[(fx,x,mt,st,coord,pam) for _,x,mt,st,coord,pam in rows]
    else:
        m=target_length if mode=='fixed' and target_length else length
        if not 1<=start1 or start1-1+m>len(s):raise ValueError('Activator不足以覆盖指定窗口；不自动加尾巴。')
        target=s[start1-1:start1-1+m]
        spacer=revcomp(target,'RNA') if mode=='redesign' else clean_sequence(fixed_spacer,'RNA')
        rows=[(spacer,target,material,'+',start1,'NOT_REQUIRED_FOR_THIS_ss_PROFILE')]
    if mode not in ('redesign','fixed'):raise ValueError('guide模式必须redesign或fixed')
    out=[]
    for spacer,target,mt,strand,coord,pam in rows:
        if not p['range'][0]<=len(spacer)<=p['range'][1]:raise ValueError('固定spacer长度与Cas配置不符')
        # Put actual guide at A 5'->3', actual target at B 3'->5' in alignment.
        al=align_to_window(spacer,target,1,len(spacer),'RNA',mt)
        out.append({'profile':profile,'spacer_5to3':spacer,'guide_5to3':tmpl.replace('{spacer}',spacer),
                    'activator_target_5to3':target,'target_material':mt,'alignment':al,
                    'mismatch_count':sum(x['kind']=='mismatch' for x in al['columns']),
                    'gap_count':sum(x['kind'].startswith('gap') for x in al['columns']),
                    'strand_reference':strand,'coordinate_1':coord,'PAM':pam,'source':p['source'],
                    'status':'UNVALIDATED_SEQUENCE_ONLY_NO_CAS_ACTIVITY_PREDICTION'})
    return out
