"""Generate data-based draft figures from preserved QA evidence."""
import json,zipfile,csv,io
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
ROOT=Path(__file__).resolve().parents[1];q=ROOT/'qa/rc3';out=ROOT/'docs/paper/figures';out.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','pdf.fonttype':42})
def save(fig,name):
 fig.tight_layout();fig.savefig(out/(name+'.svg'),bbox_inches='tight');fig.savefig(out/(name+'.png'),dpi=300,bbox_inches='tight');plt.close(fig)
a=json.loads((q/'external_affinity.json').read_text());r=[v for v in a['rows'] if v['qualifier']=='='];x=np.array([v['measured_kd_nM'] for v in r]);y=np.array([v['predicted_kd_nM'] for v in r]);fig,ax=plt.subplots(figsize=(4.8,4.4));lim=(min(x.min(),y.min())*.65,max(x.max(),y.max())*1.5);ax.plot(lim,lim,'--',c='0.45',label='Identity');ax.fill_between(lim,np.array(lim)/10,np.array(lim)*10,color='0.85',label='Within tenfold');ax.scatter(x,y,c='#286C83',s=35,edgecolors='white',linewidths=.5,zorder=3);ax.set(xscale='log',yscale='log',xlim=lim,ylim=lim,xlabel='Published ITC $K_d$ (nM)',ylabel='Local NN reference $K_d$ (nM)',title='OTA complementary-strand affinity');ax.text(.04,.96,'n = 20 finite values\nSpearman ρ = 0.729\nMAE = 1.023 log₁₀ units',transform=ax.transAxes,va='top');ax.legend(loc='lower right',frameon=False,fontsize=8);save(fig,'OTA_affinity_comparison')
fig,axs=plt.subplots(1,3,figsize=(11,3.6),sharey=True);summary=json.loads((q/'cases/summary.json').read_text());
for ax,c in zip(axs,summary['rows']):
 with zipfile.ZipFile(q/'cases'/(c['case']+'_MODEL.zip')) as z:rows=json.loads(z.read('results_MODEL.json'))['candidates']
 ax.scatter([v['blank_pct'] for v in rows],[v['focus_total_pct'] for v in rows],s=9,alpha=.3,c='#286C83');ax.axvline(5,ls='--',c='0.4');ax.axhline(90,ls=':',c='0.4');ax.set(xlabel='Blank free blocker (%)',title=c['case']+'\n'+str(c['designs'])+' records',xlim=(-2,102),ylim=(-2,102));
axs[0].set_ylabel('Total free blocker (%)');fig.suptitle('Conditional equilibrium scenarios (not experimental response)',fontsize=12);save(fig,'Cross_target_tradeoffs_MODEL')
fig,ax=plt.subplots(figsize=(5.2,3.5));r=json.loads((ROOT/'qa/scaling.json').read_text())['rows'];x=[v['n'] for v in r];y=np.array([v['median_seconds'] for v in r]);ax.errorbar(x,y,yerr=[y-[v['min_seconds'] for v in r],[v['max_seconds'] for v in r]-y],marker='o',c='#286C83',capsize=3);ax.set(xlabel='Candidates in first batch',ylabel='Screening time (s)',title='RC3 synthetic local-NN benchmark');ax.text(.03,.94,'3 independent processes per size\nNo ZIP export or external engine',transform=ax.transAxes,va='top',fontsize=8);save(fig,'RC3_runtime_synthetic')
