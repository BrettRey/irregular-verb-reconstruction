"""Independent calculations with no imports from study scripts."""
import csv
import numpy as np
from scipy.special import softmax,logsumexp
from scipy.optimize import minimize
from pathlib import Path
root=Path(__file__).resolve().parent.parent
def read(path):
    with (root/path).open() as stream:return {r['verb']:r for r in csv.DictReader(stream)}
r=read('verbs.csv')
panel=read('results/period_counts.csv')
sample=[v for v in panel if v in r and r[v]['middle']=='1']
for limit in [0,5]:
    s=[v for v in sample if float(panel[v]['me'])>=limit]
    alive=np.array([int(r[v]['modern']) for v in s],bool)
    print('min count',limit,len(s),'losses',sum(~alive),'zeros',sum(float(panel[v]['me'])==0 for v in s))
    for key,offset in [('celex',0),('me',.1),('me',.5),('me',1),('me',0)]:
        if not limit and not offset and key=='me':continue
        x=np.log([float(panel[v][key])+offset for v in s])
        x-=x.mean()
        for scale in (1,2):
            a=np.linspace(-10,3,130*scale+1)[:,None]
            b=np.linspace(-2.4,1.6,200*scale+1)
            lp=-.5*((a+2)/2)**2-.5*(b/.6)**2
            for u,y in zip(x,alive):
                h=np.exp(a+b*u)
                lp+=-h if y else np.log1p(-np.exp(-h))
            p=softmax(lp,axis=None).sum(0)
            print(key,offset,scale,b[np.searchsorted(p.cumsum(),[.05,.5,.95])])
f=np.array([float(t['manuscript'])/3310984 for t in r.values()])
x=np.log(f*1000)
y=np.array([int(t['modern'])+int(t['middle']) for t in r.values()])
a=np.linspace(-5,2,282)[:,None]
b=np.linspace(-1.6,.6,222)
prior=-.5*((a+1.5)/1.5)**2-.5*(b/.6)**2
def likelihood(x,y):
    h=np.exp(a+x*b)
    return (np.log(-np.expm1(-.25*h)),np.log(-np.expm1(-.75*h))-.25*h,-h)[y]
base=prior+sum(likelihood(u,k) for u,k in zip(x,y))
inferred=[i for i,v in enumerate(r) if r[v]['assumed_middle']=='1']
assert len(inferred)==22
for selected in [[],['dig'],['dive'],['dig','dive'],[list(r)[i] for i in inferred]]:
    for event in (None,0,1):
        lp=base.copy()
        for v in selected:
            i=list(r).index(v)
            assert i in inferred
            lp-=likelihood(x[i],2)
            if event!=None:lp+=likelihood(x[i],event)
        mean=(softmax(lp,axis=None)*b).sum()
        print(len(selected),selected[:2],event,mean,4**-mean)
for N in [100000,1000000,10000000]:
    for equal in [False,True]:
        count=N*(np.full_like(f,f.mean()) if equal else f)
        q=np.exp(-.21*count)
        late=np.exp(-.01*count)-q
        live=-np.expm1(-.01*count)
        def risk(z):
            h=np.exp(z[0]+x*z[1])
            return np.sum(q*(-np.log(-np.expm1(-.25*h)))+late*(.25*h-np.log(-np.expm1(-.75*h)))+live*h)
        result=minimize(risk,[-1,-.4],method='Nelder-Mead',options=dict(xatol=1e-9,fatol=1e-10))
        assert result.success
        print('exposure',N,'equal',equal,'expected losses',q.sum(),late.sum(),'MLE',result.x)
        if not equal:
            print('mean apparent cumulative hazards in classes 6 to 1',[-np.log(live[[int(t['table_bin'])==k for t in r.values()]].mean()) for k in range(6,0,-1)])
        else:assert abs(result.x[1])<1e-5
