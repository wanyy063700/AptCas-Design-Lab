"""Local browser workflow adapter. Scientific generation/evaluation stays in aptcas.studio.
Only one live iterator per local server; completed batches keep their own immutable exports.
"""
from __future__ import annotations
import copy, io, itertools, json, tempfile, zipfile
from pathlib import Path
from aptcas import __version__
from aptcas.unified import validate, build_design, edit_specs, substitution_count, non_sub_edits
from aptcas.offset import count_offset, validate_offset
from aptcas.studio import BatchPlan, preview
from aptcas.unified_export import bundle, summary
from aptcas.provenance import file_manifest, fingerprint
from aptcas.sequences import clean_sequence

BATCH_MAX=1000
EXTERNAL_MAX=100
PREVIEW_LIMIT=50000
HISTORY_MAX=100
HISTORY_BYTES=128*1024*1024


def checked(raw):
    c=validate(raw)
    if len(c['aptamer'])>200 or len(c['target_doses'])>21 or c['max_engine_jobs']>EXTERNAL_MAX or c['export_top']>5:
        raise ValueError('Browser limits: aptamer ≤200 nt, ≤21 doses (including zero and focus), ≤100 external jobs/batch, ≤5 detailed exports. Use desktop/CLI for larger settings.')
    if c['backend'] not in ('none','local_nn_reference','vienna'):
        raise ValueError('Unsupported browser backend; NUPACK is disabled.')
    return c


def window_checked(c,w):
    if not isinstance(w,(list,tuple)) or len(w)!=2 or any(type(x) is not int for x in w):
        raise ValueError('Aptamer window must be two integers (start, length).')
    s,l=w
    if not 1<=s<=len(c['aptamer']) or not 4<=l<=len(c['aptamer'])-s+1:
        raise ValueError('Window is outside the aptamer (minimum 4 nt).')
    return s,l


def reference_preview(c,w):
    return build_design(c,*window_checked(c,w),'Reference','')


class StudioSession:
    def __init__(self):
        self.temp=tempfile.TemporaryDirectory(prefix='aptcas-browser-')
        self.root=Path(self.temp.name)
        self.jobs={};self.batches={};self.active=None;self.plan=None;self.pending=None
        self.next_job=1;self.bytes=0

    def close(self):self.temp.cleanup()

    def lookup(self,loc):
        if not isinstance(loc,dict):raise ValueError('Select a candidate from a completed batch.')
        b=self.batches.get(loc.get('batch'));i=loc.get('index')
        if b is None or type(i) is not int or not 0<=i<b['count']:
            raise ValueError('Candidate is no longer available in this session.')
        with zipfile.ZipFile(b['path']) as z:
            d=json.loads(z.read('results_MODEL.json'))
        return d['config'],d['candidates'][i]

    def prepare(self,q):
        c=checked(q['config']);mode=q['mode'];w=None;p=None;region=None
        if mode not in ('offset','reference','variants','parent'):raise ValueError('Unknown design mode.')
        if mode=='offset':c['offset']=validate_offset(c)
        if mode=='variants':w=window_checked(c,q.get('window'))
        if mode=='parent':
            source,p=self.lookup(q.get('parent'))
            if any(c[k]!=source[k] for k in ('aptamer','a_material','b_material')):
                raise ValueError('Parent refinement requires the original aptamer and strand materials. Start a new reference search for a different aptamer.')
            r=q.get('region')
            if not isinstance(r,list) or any(type(x) is not int for x in r) or not set(r)<=set(range(1,p['core_length']+1)):
                raise ValueError('Select valid original reference-B positions.')
            region=sorted(set(r));w=(p['start1'],p['core_length'])
            if c['manual_edits'].strip():raise ValueError('Manual edit strings are not used in parent refinement. Clear them first; existing parent edits are inherited automatically.')
            # Missing tails inherit, explicit empty strings remove. This must happen before preview as well as generation.
            for k in ('5','3'):
                if 'extension_'+k not in q['config']:c['extension_'+k]=p['tail_'+k]
        size=q.get('batch_size',100)
        if type(size) is not int or not 1<=size<=BATCH_MAX:raise ValueError('Batch size must be 1–1000.')
        if c['backend']=='vienna':size=min(size,c['max_engine_jobs'])
        return c,mode,w,p,region,size

    def estimate(self,args):
        c,mode,w,p,region,size=args
        if mode=='offset':n=count_offset(c);exact=True
        elif mode=='reference':
            n=sum(max(0,min(c['start_max'] or len(c['aptamer']),len(c['aptamer'])-l+1)-c['start_min']+1) for l in range(c['length_min'],c['length_max']+1));exact=True
        elif mode=='parent':n,exact=preview(c,p,region,limit=PREVIEW_LIMIT)
        else:
            r=reference_preview(c,w);ref=r['reference_B']
            if not c['combined'] and not c['manual_edits'].strip():
                n=1+substitution_count(ref,c)+sum(1 for _ in non_sub_edits(ref,c));exact=True
            else:
                n=sum(1 for _ in itertools.islice(edit_specs(ref,c,'variants'),PREVIEW_LIMIT+1));exact=n<=PREVIEW_LIMIT
        # JS cannot precisely represent large combinatorial counts. Always encode as decimal strings.
        return dict(count=str(n),exact=exact,batch_size=size,batches=str((n+size-1)//size),
                    note='Design records, not unique chemical sequences. Preview does not evaluate thermodynamics; invalid manual edits or excessive final lengths may still stop generation.')

    def preview(self,q):
        args=self.prepare(q);c,mode,w,p,region,size=args
        out=self.estimate(args)
        if mode=='variants':p=reference_preview(c,w)
        if p:out['reference_B']=p['reference_B'];out['parent_operation']=p['operation'];out['parent_blocker']=p['blocker']
        return out

    def _capacity(self):
        if len(self.batches)>=HISTORY_MAX or self.bytes>=HISTORY_BYTES:
            raise ValueError('Local history capacity reached. Download history before clearing it or starting a new server. No earlier batches were deleted.')

    def start(self,q):
        self._capacity()
        if self.pending is not None:raise ValueError('A computed batch is awaiting export. Retry Next batch before starting a new task.')
        args=self.prepare(q);c,mode,w,p,region,size=args
        est=self.estimate(args)
        if int(est['count'])<1:raise ValueError('No legal design windows.')
        if self.plan and self.plan.has_more and q.get('replace_active') is not True:
            raise ValueError('An unfinished task exists. Continue it or explicitly confirm starting a new task.')
        new=BatchPlan(c,'variants' if mode=='parent' else mode,w,p,region,size)
        if self.active and self.jobs[self.active]['status']=='ACTIVE':self.jobs[self.active]['status']='STOPPED_BY_USER'
        jid=f'J{self.next_job:04d}';self.next_job+=1
        self.jobs[jid]=dict(id=jid,mode=mode,estimate=est,config_sha256=fingerprint(new.c),
                            parent=q.get('parent') if p else None,region=region,status='ACTIVE',processed=0,batch_ids=[])
        self.active=jid;self.plan=new
        return self.next()

    def next(self):
        self._capacity()
        if self.plan is None or self.active is None:raise ValueError('Start a design task first.')
        j=self.jobs[self.active]
        if self.pending is None:
            try:self.pending=self.plan.next()
            except Exception:
                if not self.plan.has_more:j['status']='GENERATION_STOPPED' if self.plan.generation_error else 'COMPLETE'
                raise
        r=self.pending;b=r['batch'];bid=f'{self.active}_B{b["number"]:04d}'
        # Export before advancing browser history. On failure pending remains retryable.
        data=bundle(r)
        path=self.root/(bid+'.zip');path.write_bytes(data)
        rs=[summary(x) for x in r['candidates']]
        for i,x in enumerate(rs):x.update(batch_id=bid,row_index=i)
        meta=dict(id=bid,job=self.active,count=len(rs),number=b['number'],processed=b['processed'],has_more=b['has_more'],
                  provenance=r['provenance'],config_sha256=r['provenance']['config_sha256'])
        self.batches[bid]={**meta,'path':path,'rows':rs};self.bytes+=len(data)
        j['batch_ids'].append(bid);j['processed']=b['processed'];j['status']='ACTIVE' if b['has_more'] else 'COMPLETE'
        self.pending=None
        return dict(batch=meta,state=self.state())

    def state(self):
        return dict(active=self.active,can_continue=bool(self.plan and (self.plan.has_more or self.pending is not None)),
                    jobs=list(self.jobs.values()),batches=[{k:v for k,v in b.items() if k not in ('path','rows')} for b in self.batches.values()],
                    bytes=self.bytes,limits=dict(batches=HISTORY_MAX,bytes=HISTORY_BYTES,batch_size=BATCH_MAX,external_jobs=EXTERNAL_MAX))

    def results(self,q):
        job=q.get('job');batch=q.get('batch')
        if job not in self.jobs:raise ValueError('Choose a completed job.')
        bs=[b for b in self.batches.values() if b['job']==job and (not batch or b['id']==batch)]
        rows=[r for b in bs for r in b['rows']]
        query=str(q.get('search','')).lower();kind=q.get('edit','');status=q.get('status','')
        def match(r):
            if query not in (str(r['candidate'])+' '+str(r['blocker'])).lower():return False
            if kind and r['edit_type']!=kind:return False
            if status=='blank' and r['check_blank']!='PASS':return False
            if status=='pass' and r['overall_status']!='MODEL_CRITERIA_MET_UNVALIDATED':return False
            if status=='known' and r['focus_total_pct'] is None:return False
            return True
        filtered=[r for r in rows if match(r)]
        key=q.get('sort','')
        if key in ('blank_pct','focus_total_pct','focus_net_pp','KdB_nM'):
            direction=-1 if key in ('focus_total_pct','focus_net_pp') else 1
            filtered.sort(key=lambda x:(x[key] is None,direction*(x[key] or 0)))
        page=q.get('page',1)
        if type(page) is not int or page<1:raise ValueError('Invalid page.')
        k=100
        known=[r for r in filtered if r['blank_pct'] is not None and r['focus_total_pct'] is not None]
        stride=max(1,(len(known)+1999)//2000)
        return dict(rows=filtered[(page-1)*k:page*k],total=len(rows),matched=len(filtered),page=page,page_size=k,
                    edit_types=sorted({r['edit_type'] for r in rows}),plot=[[r['blank_pct'],r['focus_total_pct']] for r in known[::stride]],plot_total=len(known))

    def detail(self,q):
        c,r=self.lookup(q)
        return dict(config=c,record=r)

    def archive(self,q):
        if q.get('batch'):
            b=self.batches.get(q['batch'])
            if b is None:raise ValueError('Batch unavailable.')
            return b['path'].read_bytes(),b['id']+'_MODEL.zip'
        # Preserve independent provenance, including stopped jobs. Never flatten duplicate display IDs.
        chosen=[b for b in self.batches.values() if not q.get('job') or b['job']==q['job']]
        if not chosen:raise ValueError('No completed batches to export.')
        ids={b['job'] for b in chosen};files={b['id']+'_MODEL.zip':b['path'].read_bytes() for b in chosen}
        meta=dict(version=__version__,scope='Completed batches only; not an experimental dataset or resumable iterator.',
                  jobs=[j for j in self.jobs.values() if j['id'] in ids],batches=[{k:v for k,v in b.items() if k not in ('path','rows')} for b in chosen])
        files['History.json']=json.dumps(meta,ensure_ascii=False,indent=2,allow_nan=False).encode()
        files['manifest.json']=json.dumps(file_manifest(files),indent=2).encode()
        out=io.BytesIO()
        with zipfile.ZipFile(out,'w',compression=zipfile.ZIP_DEFLATED) as z:
            for name,data in files.items():z.writestr(name,data)
        return out.getvalue(),'AptCas_Batch_History.zip'

    def reset(self):
        if self.pending is not None:raise ValueError('Retry export of the pending batch before resetting, or close the server to discard it.')
        self.close();self.__init__();return self.state()
