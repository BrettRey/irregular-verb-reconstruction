"""Conditional sensitivity to outcome-dependent citation in the 177-verb cohort.
Run with Python, NumPy and SciPy. No imports from the original fits.
OR = odds of citation for an irregular later lost / odds for a modern survivor.
"""
import csv
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre,logsumexp,softmax,expit,logit
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
root=Path(__file__).resolve().parents[1]
with (root/'verbs.csv').open() as f: rows=list(csv.DictReader(f))
with (root/'historical/cohort_labels.csv').open() as f: lookup={r['verb']:r for r in csv.DictReader(f)}
surv=np.array([r['modern']=='1' for r in rows])
cit=np.array([lookup[r['verb']]['me_ref']!='N' for r in rows])
cls=np.array([int(r['table_bin']) for r in rows])
x=np.log([int(r['manuscript'])/3310.984 for r in rows])
assert np.array_equal(cit|surv,[r['middle']=='1' for r in rows])
assert np.array_equal(~cit&surv,[r['assumed_middle']=='1' for r in rows])
spec=['complete',.25,.5,1,2,4,8,16,32,'separate','weak','central']
def moments(group,order):
    # Integrate the citation part of the likelihood once for each potential
    # number of unrecorded late losses. Constants cancel WITHIN a scenario.
    node,w=roots_legendre(order); p=(node+1)/2
    a=sum(group&surv&cit);b=sum(group&surv&~cit)
    c=sum(group&~surv&cit);n=sum(group&~surv&~cit)
    powers=np.arange(n+1)
    out=[]
    for mode in spec:
        if mode=='complete':out.append(1.*(powers==0));continue
        if mode=='weak':
            u=np.sin(np.pi*p/2)**2;weight=w # beta(.5,.5) by substitution
        else:
            u=p;weight=w*(u*(1-u) if mode=='central' else 1.)
        q=expit(logit(u)+np.log(mode)) if isinstance(mode,(int,float)) else u
        density=weight*q**c
        if mode!='separate':density=density*u**a*(1-u)**b
        out.append((density/density.sum())@((1-q[:,None])**powers))
    return np.array(out)
def fit(order,step,year=1100,broad=False):
    z,w=roots_legendre(order)
    limit=8 if broad else 4
    alpha=6*z[:,None]-2 if broad else 3.5*z[:,None]-1.5
    beta=1.1*z-.5
    logprior=np.log(w[:,None]*w)-.5*(((alpha+1.5)/1.5)**2+(beta/.6)**2)
    h=np.exp(alpha[:,:,None]+beta[:,None]*x)
    live=h[:,:,surv].sum(2)
    late=h[:,:,cit&~surv]
    groups=[]
    for g in range(1,7):
        target=(cls==g)&~surv&~cit
        if target.any():groups.append((h[:,:,target].reshape(-1,target.sum()).T.copy(),moments(cls==g,order*2)))
    def likelihood(delta):
        early=np.exp(-delta/2)*(year-800)/1200
        later=np.exp(delta/2)*(2000-year)/1200
        common=logprior-.5*delta**2-(early+later)*live-early*late.sum(2)+np.log(-np.expm1(-later*late)).sum(2)
        mass=common.reshape(1,-1)
        moved=0
        for H,M in groups:
            # Polynomial coefficient j sums over latent allocations with j late losses.
            A=-np.expm1(-early*H)
            B=np.exp(-early*H)*(-np.expm1(-later*H))
            coeff=np.zeros((len(H)+1,H.shape[1]));coeff[0]=1
            for i,(a,b) in enumerate(zip(A,B)):
                coeff[1:i+2]=a*coeff[1:i+2]+b*coeff[:i+1]
                coeff[0]*=a
            norm=M@coeff
            mass=mass+np.log(norm)
            moved=moved+((M*np.arange(len(M.T)))@coeff)/norm
        total=logsumexp(mass,axis=1)
        post=np.exp(mass-total[:,None])
        return total,(post*moved).sum(1),post.reshape(len(spec),order,order).sum(1)
    grid=np.linspace(-limit,limit,round(2*limit/step)+1)
    logs,expected,bmass=map(np.array,zip(*(likelihood(t) for t in grid)))
    for j,key in enumerate(spec):
      for sd in ([.5,1.,2.] if broad else [1.]):
        adjusted=logs[:,j]+.5*grid**2*(1-1/sd**2)
        weight=np.exp(adjusted-adjusted.max())
        cum=CubicSpline(grid,weight).antiderivative()
        def cdf(t):return (cum(t)-cum(-limit))/(cum(limit)-cum(-limit))
        quant=np.exp([brentq(lambda t:cdf(t)-q,-limit,limit) for q in (.05,.5,.95)])
        mean=np.average(expected[:,j],weights=weight)
        slope=np.average(bmass[:,j,:]@beta,weights=weight)
        print(year,order,step,key,*np.round([*quant,1-cdf(0),mean,slope,sd],6),flush=True)
if __name__=='__main__':
    print('boundary order delta_step scenario q05 median q95 Pr_above_one expected_uncited_late mean_beta prior_sd_delta')
    fit(52,.08)
    fit(84,.04)
    fit(84,.04,1200)
    spec=['complete',1,4]
    fit(92,.08,broad=True)
    fit(132,.08,broad=True)
