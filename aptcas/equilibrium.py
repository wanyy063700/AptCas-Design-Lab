"""Mass balance in M, explicit species and standard state (1 M).
A/B folding ensembles may enter through effective association free energies.
Never mix an MFE binding energy with an ensemble association free energy.
"""
import math
import numpy as np
from scipy.optimize import least_squares
from scipy.integrate import solve_ivp
R_KCAL=0.00198720425864083


def kd_from_dg(dg,celsius):
    if not math.isfinite(dg): raise ValueError('自由能非有限。')
    z=dg/(R_KCAL*(celsius+273.15))
    if not -690<z<690: raise ValueError('Kd超出数值范围。')
    return math.exp(z) # M, standard state 1 M


def mass_balance(totals, reactions):
    """totals[name]=M; reactions [(species,{monomer:stoich},lnK_M_based)].
    Homodimer concentrations are K*a*a; derivative consumes 2a.
    lnK includes any symmetry correction supplied by thermodynamic engine.
    """
    keys=list(totals);t=np.array([totals[k] for k in keys],float)
    if not len(keys) or not np.all(np.isfinite(t)&(t>0)): raise ValueError('总浓度必须为有限正数。')
    sto=np.array([[int(r[1].get(k,0)) for k in keys] for r in reactions],float).reshape(-1,len(keys))
    lnK=np.array([r[2] for r in reactions],float)
    if not np.isfinite(lnK).all(): raise ValueError('lnK非有限。')
    def evaluate(logfree):
        logc=lnK+sto@logfree
        return np.exp(np.clip(logc,-745,300))
    def fun(logfree):
        c=evaluate(logfree)
        return np.log((np.exp(logfree)+sto.T@c)/t)
    def jac(logfree):
        f=np.exp(logfree);c=evaluate(logfree);used=f+sto.T@c
        return (np.diag(f)+sto.T@(c[:,None]*sto))/used[:,None]
    # Strong binders require initial free below totals, not bounded on boundary.
    logt=np.log(t);best=None
    for shift in (2.,10.,30.,80.):
        sol=least_squares(fun,logt-shift,jac=jac,bounds=(np.full(len(keys),-700.),logt),
                          xtol=1e-12,ftol=1e-12,gtol=1e-12,max_nfev=1500)
        err=float(np.max(np.abs(fun(sol.x))))
        if best is None or err<best[0]:best=(err,sol)
        if err<1e-8:break
    err,sol=best
    if err>1e-6:raise RuntimeError(f'质量守恒求解未收敛，误差={err:g}')
    values={k:float(v) for k,v in zip(keys,np.exp(sol.x))}
    values.update({r[0]:float(v) for r,v in zip(reactions,evaluate(sol.x))})
    return {'concentrations_M':values,'max_log_mass_error':err,'max_relative_mass_error':float(np.max(np.abs(np.expm1(fun(sol.x))))),'species_model':'monomers + explicitly listed complexes'}


def dimer_reactions(dg_assoc,celsius):
    names={'AA':{'A':2},'AB':{'A':1,'B':1},'BB':{'B':2}}
    rt=R_KCAL*(celsius+273.15)
    return [(name,names[name],-float(g)/rt) for name,g in dg_assoc.items() if name in names and g is not None and math.isfinite(g)]


def conditional_release(a_nM,b_nM,kdb_nM,p_nM,kdp_nM,kon_b=None,kon_p=None,seconds=1800.,points=121):
    vals=(a_nM,b_nM,kdb_nM,p_nM,kdp_nM)
    if not all(np.isfinite(x) and x>0 for x in (a_nM,b_nM,kdb_nM,kdp_nM)) or not np.isfinite(p_nM) or p_nM<0: raise ValueError('A/B与两个Kd必须为正数，靶标浓度可为0，单位nM。')
    a,b,kb,p,kp=[v*1e-9 for v in vals]
    rB=('AB',{'A':1,'B':1},-math.log(kb));rP=('AP',{'A':1,'P':1},-math.log(kp))
    blank=mass_balance({'A':a,'B':b},[rB])['concentrations_M']
    end=mass_balance({'A':a,'B':b,'P':p},[rB,rP])['concentrations_M'] if p>0 else {**blank,'P':0.,'AP':0.}
    ab0=blank['AB'];net=ab0-end['AB']
    result={'model':'CONDITIONAL_1TO1_EXCLUSIVE_BINDING_NO_HOMODIMERS_NO_CAS',
            'blank_AB_nM':ab0*1e9,'equilibrium_AB_nM':end['AB']*1e9,
            'blank_free_B_pct':100*blank['B']/b,'net_release_nM':net*1e9,
            'equilibrium_net_release_pct_of_AB0':100*net/ab0 if ab0>1e-30 else None,
            'protein_stoichiometric_upper_nM':p_nM,'time_rows':[]}
    if kon_b is None or kon_p is None:return result
    if not all(np.isfinite(v) and v>0 for v in (kon_b,kon_p,seconds)):
        raise ValueError('kon与观察时间必须为正。')
    # Integrate in nM for numerical scaling; kon converted M^-1 s^-1 -> nM^-1 s^-1.
    offb=kon_b*kb;offp=kon_p*kp
    def rhs(t,y):
        ab,ap=y;af=a_nM-ab-ap;bf=b_nM-ab;pf=p_nM-ap
        return [kon_b*1e-9*af*bf-offb*ab,kon_p*1e-9*af*pf-offp*ap]
    ts=np.linspace(0,seconds,int(points))
    sol=solve_ivp(rhs,(0,seconds),[ab0*1e9,0.],method='Radau',t_eval=ts,rtol=1e-8,atol=1e-9)
    if not sol.success:raise RuntimeError(sol.message)
    ab,ap=sol.y
    allc=np.vstack((ab,ap,a_nM-ab-ap,b_nM-ab,p_nM-ap))
    if np.min(allc)<-1e-6:raise RuntimeError('时间求解出现显著负浓度。')
    result['time_rows']=[{'time_s':float(t),'AB_nM':float(x),'AP_nM':float(z),'net_release_nM':float(ab0*1e9-x),
                         'net_release_pct_of_AB0':float(100*(ab0*1e9-x)/(ab0*1e9))} for t,x,z in zip(ts,ab,ap)]
    return result
