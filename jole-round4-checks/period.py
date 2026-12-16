"""Independent period-contrast check via continuous quadrature.
Integrate log baseline and slope by Legendre rules, then delta via a cubic spline.
Integrate gamma multipliers with direct elementary survivor functions.
"""
import csv
from pathlib import Path
import numpy as np
from scipy.special import logsumexp,roots_legendre
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
root=Path(__file__).resolve().parent.parent
with (root/'verbs.csv').open() as f: rows=list(csv.DictReader(f))
x=np.array([float(r['manuscript'])/3310.984 for r in rows])
y=np.array([int(r['modern'])+int(r['middle']) for r in rows])
def logmass(order,var,year):
    z,w=roots_legendre(order)
    a=z[:,None]*3.5-1.5
    b=1.1*z-.5
    prior=np.log(w[:,None]*w)-.5*((b/.6)**2+((a+1.5)/1.5)**2)
    h=np.exp(a[:,:,None])*x**b[:,None]
    early,late,live=[h[:,:,y==i] for i in range(3)]
    def S(t):
        if var==0:return np.exp(-t)
        if var==.5:return 4/(2+t)**2
        return 1/(1+t)
    def mass(delta):
        t=(year-800)/1200*np.exp(-delta/2)
        u=t+(2000-year)/1200*np.exp(delta/2)
        with np.errstate(divide='ignore'):
            ll=np.log(1-S(t*early)).sum(2)+np.log(S(t*late)-S(u*late)).sum(2)+np.log(S(u*live)).sum(2)
        return logsumexp(prior+ll)-.5*delta**2
    d=np.linspace(-4,4,161)
    l=np.array(list(map(mass,d)))
    c=CubicSpline(d,np.exp(l-l.max())).antiderivative()
    def cdf(v):return (c(v)-c(-4))/(c(4)-c(-4))
    return np.r_[[np.exp(brentq(lambda v:cdf(v)-q,-4,4)) for q in (.05,.5,.95)],1-cdf(0)]
if __name__=='__main__':
    print('year variance order ratio q05 q50 q95 P(ratio>1)')
    for year,var in [(1100,0),(1200,0),(1100,.5),(1100,1)]:
        for order in (52,84):
            result=logmass(order,var,year)
            print(year,var,order,result,flush=True)
