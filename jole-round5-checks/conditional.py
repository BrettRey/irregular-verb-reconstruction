"""Second implementation using direct products, independent citation quadrature
and piecewise linear integration over log rate ratio. Also fit constant annual rates."""
from pathlib import Path
import csv
import numpy as np
from scipy.special import logsumexp,softmax,roots_legendre
from scipy.integrate import cumulative_trapezoid
root=Path(__file__).resolve().parents[1]
with (root/'verbs.csv').open() as stream: data=list(csv.DictReader(stream))
v=np.array([int(r['modern']) for r in data],bool)
m=np.array([int(r['middle']) for r in data],bool)
missing=np.array([int(r['assumed_middle']) for r in data],bool)
g=np.array([int(r['table_bin']) for r in data])
f=np.array([float(r['manuscript'])/3310.984 for r in data])
a=np.linspace(-5,2,141)[None,:]
b=np.linspace(-1.6,.6,111)[:,None]
base=-.5*((b/.6)**2+((a+1.5)/1.5)**2)
H=np.exp(a[:,:,None])*f**b[:,None]
odds=np.array([.5,1.,2.,4.,16.,np.inf])
p,w=roots_legendre(56);p=(p+1)*.5
def setup():
    for j in range(1,7):
        k=(g==j)
        yes=(k&v&~missing).sum()
        no=(k&missing).sum()
        late=(k&m&~v).sum()
        n=(k&~m).sum()
        print('class',j,'cited survivor, missing survivor, cited loss, uncited loss',yes,no,late,n,flush=True)
        if n:
            q=1/(1+(1-p)/p/odds[:,None])
            W=w*p**yes*(1-p)**no*q**late
            yield H[:,:,k&~m],q,W/W.sum(1,keepdims=True)
groups=list(setup())
L=H[:,:,~v&m];T=H[:,:,v].sum(2)
def likelihood(delta):
    t=.25*np.exp(-delta/2);u=.75*np.exp(delta/2)
    with np.errstate(divide="ignore"):common=base-T*(t+u)+np.log(np.exp(-t*L)-np.exp(-(t+u)*L)).sum(2)
    lp=np.broadcast_to(common,(len(odds),*common.shape)).copy()
    for h,q,W in groups:
        # Evaluate degree n polynomial at Chebyshev points in citation probability.
        # Interpolate log-free likelihood through each of the 56 integration nodes.
        n=h.shape[2]
        nodes=np.polynomial.chebyshev.chebpts1(n+1)
        vand=np.polynomial.chebyshev.chebvander(nodes,n)
        poly=np.polynomial.chebyshev.chebvander(2*q-1,n)
        weights=(W[:,:,None]*poly).sum(1)@np.linalg.inv(vand)
        s=np.exp(-t*h);end=np.exp(-(t+u)*h)
        values=np.stack([np.prod((1-end)-(s-end)*(.5+.5*node),axis=2) for node in nodes])
        result=(weights@values.reshape(n+1,-1)).reshape(lp.shape)
        # Evaluate directly near cancellations. Direct computation suffices for complete documentation.
        result[-1]=np.prod(1-s,axis=2)
        for j in range(len(odds)-1):
            mask=result[j]<1e-7*values[0]
            if mask.any():
                r=1-end[mask]; z=s[mask]-end[mask]
                result[j,mask]=sum(wt*np.prod(r-d*z,axis=1) for d,wt in zip(q[j],W[j]))
        lp+=np.log(result)
    return lp
if __name__=='__main__':
    lp=likelihood(0)
    means=(softmax(lp.reshape(len(odds),-1),axis=1).reshape(lp.shape)*b).sum((1,2))
    for key,avg in zip(odds,means):print('fixed rate',key,'mean beta, fourfold multiplier',round(avg,6),round(4**-avg,6),flush=True)
    grid=np.linspace(-4,4,401)
    l=np.array([logsumexp(likelihood(d),axis=(1,2))-.5*d*d for d in grid])
    cumulative=cumulative_trapezoid(np.exp(l-l.max(0)),grid,axis=0,initial=0.)
    with Path(__file__).with_name('selection.txt').open() as s:
        reference={r[3]:np.array(r[4:7],float) for r in map(str.split,s) if r[:2]==['1100','84']}
    for key,c in zip(odds,cumulative.T):
        quant=np.exp(np.interp([.05,.5,.95],c/c[-1],grid))
        print('period ratio',key,quant,flush=True)
        np.testing.assert_allclose(quant,reference['complete' if np.isinf(key) else f'{key:g}'],rtol=.002)
