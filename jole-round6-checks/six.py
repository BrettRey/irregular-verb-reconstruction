"""Refit using class centres across four or six classes, before and after deletion."""
import csv,numpy as np
from pathlib import Path
from scipy.optimize import minimize
from scipy.special import softmax
base=Path(__file__).resolve().parents[1]
with (base/'jole-class-counts.csv').open() as f:rows=list(csv.DictReader(f))[:6]
for n in [4,6]:
 for omit in [0,1]:
    f=np.array([float(r['centre']) for r in rows[:n]])*1000
    y=np.array([[int(r[t]) for t in ('800','1100','2000')] for r in rows[:n]])
    y[0]-=omit
    def ll(a,b):
        h=np.exp(a[...,None]+b[...,None]*np.log(f))
        return (-.25*h*y[:,1]-.75*h*y[:,2]+(y[:,0]-y[:,1])*np.log(-np.expm1(-.25*h))+(y[:,1]-y[:,2])*np.log(-np.expm1(-.75*h))).sum(-1)
    fit=minimize(lambda ab:-ll(*ab),[-1.,-.5],method='BFGS')
    assert np.max(abs(fit.jac))<1e-4
    a=np.linspace(-5,2,282)[None,:];b=np.linspace(-1.6,.6,222)[:,None]
    mass=softmax(ll(a,b)-.5*((b/.6)**2+((a+1.5)/1.5)**2),axis=None).sum(1)
    print(n,omit,'mle',fit.x[1],'posterior',mass@b[:,0],'interval',b[np.searchsorted(mass.cumsum(),[.05,.95]),0])
