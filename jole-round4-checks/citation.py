"""Sensitivity only. Model a missing Middle English citation conditional on persistence.
Integrate class citation probabilities analytically by polynomial-exact Jacobi rules.
No project code imports. Normalization constants independent of hazards cancel.
"""
import csv
from pathlib import Path
import numpy as np
from scipy.special import roots_jacobi,roots_legendre,logsumexp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
root=Path(__file__).resolve().parents[1]
with (root/'verbs.csv').open() as f:rows=list(csv.DictReader(f))
with (root/'historical/cohort_labels.csv').open() as f:labels={r['verb']:r for r in csv.DictReader(f)}
x=np.log([float(r['manuscript'])/3310.984 for r in rows])
y=np.array([int(r['middle'])+int(r['modern']) for r in rows])
cited=np.array([labels[r['verb']]['me_ref']!='N' for r in rows])
group=np.array([int(r['table_bin']) for r in rows])
assert all(cited[y==1]) and not any(cited[y==0])
assert sum(cited&(y==2))==76 and sum(~cited&(y==2))==22
def fit(mid,k,pooled=False):
    z,w=roots_legendre(k)
    a=-1.5+3.5*z[:,None];b=1.1*z-.5
    prior=np.log(w[:,None]*w)-.5*((b/.6)**2+((a+1.5)/1.5)**2)
    h=np.exp(a[:,:,None]+b[:,None]*x)
    late=h[:,:,y==1]
    live=h[:,:,y==2].sum(2)
    groups=[]
    for g in ([0] if pooled else range(4,7)):
        include=group==g if g else y>=0
        lost=h[:,:,include&(y==0)]
        n=lost.shape[2]
        # d prior uniform, observed citations and uncited survivors contribute beta powers.
        # Remaining product has degree n in d. Integrate exactly at ceil((n+1)/2) nodes.
        nodes,weights=roots_jacobi((n+2)//2,sum(include&~cited&(y==2)),sum(include&cited))
        groups.append((lost,(1+nodes)/2,weights/weights.sum()))
    def calc(d):
        e=(mid-800)/1200*np.exp(-d/2)
        l=(2000-mid)/1200*np.exp(d/2)
        mass=prior-.5*d*d-(e+l)*live-e*late.sum(2)+np.log(-np.expm1(-l*late)).sum(2)
        for lost,nodes,weights in groups:
            A=-np.expm1(-e*lost)
            B=np.exp(-e*lost)*(-np.expm1(-l*lost))
            contrib=sum(weight*np.prod(A+(1-detect)*B,axis=2) for weight,detect in zip(weights,nodes))
            mass+=np.log(contrib)
        return logsumexp(mass)
    grid=np.linspace(-4,4,161)
    p=np.array([calc(d) for d in grid])
    C=CubicSpline(grid,np.exp(p-p.max())).antiderivative()
    def cdf(t):return (C(t)-C(-4))/(C(4)-C(-4))
    return [round(float(np.exp(brentq(lambda t:cdf(t)-q,-4,4))),6) for q in [.05,.5,.95]]
for mid in [1100,1200]:
    for k in [52,84]:
        print('by class',mid,k,fit(mid,k),flush=True)
    print('pooled',mid,84,fit(mid,84,True),flush=True)
