"""Scenario checks only. Do not edit any original state."""
from pathlib import Path
import csv
import numpy as np
from scipy.special import logsumexp,softmax
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
base=Path(__file__).resolve().parents[1]
with (base/'verbs.csv').open() as f: data=list(csv.DictReader(f))
a=np.linspace(-5,2,141)[None,:]
b=np.linspace(-1.6,.6,111)[:,None]
prior=-.5*(((a+1.5)/1.5)**2+(b/.6)**2)
H=np.exp(a[:,:,None])*np.array([int(r['manuscript'])/3310.984 for r in data])**b[:,None]
original=np.array([int(r['middle'])+int(r['modern']) for r in data])
candidates=[(),("seethe",),("seethe","yell")]
states=[]
for chosen in candidates:
 use=np.array([r['verb'] in chosen for r in data])
 assert use.sum()==len(chosen) and (original[use]==0).all()
 states.append(original+use)
grid=np.linspace(-4,4,161)
for chosen,z in zip(candidates,states):
    h0=H[:,:,z==0];h1=H[:,:,z==1];h2=H[:,:,z==2].sum(2)
    def mass(d):
        t=.25*np.exp(-d/2);u=.75*np.exp(d/2)
        return prior-.5*d*d-(t+u)*h2+np.log(-np.expm1(-t*h0)).sum(2)-t*h1.sum(2)+np.log(-np.expm1(-u*h1)).sum(2)
    expo=(softmax(mass(0),axis=None)*b).sum()
    L=np.array([logsumexp(mass(d)) for d in grid])
    F=CubicSpline(grid,np.exp(L-L.max())).antiderivative()
    rates=np.exp([brentq(lambda d:(F(d)-F(-4))/(F(4)-F(-4))-q,-4,4) for q in [.05,.5,.95]])
    print(chosen,'fixed beta',expo,'multiplier',4**-expo,'period ratio quantiles',rates,flush=True)
