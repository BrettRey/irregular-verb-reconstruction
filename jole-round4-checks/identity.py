"""Check the sensitivity of predicting the sole survivor to BNC tagging.
Uses the original grid and a second, finer quadrature. No project imports."""
from pathlib import Path
import csv
import numpy as np
from scipy.special import logsumexp
ROOT=Path(__file__).resolve().parent.parent
def read(name):
    with (ROOT/name).open() as f:return list(csv.DictReader(f))
rows=read('verbs.csv')
names=np.array([r['verb'] for r in rows])
m=np.array([int(r['middle']) for r in rows])
n=np.array([int(r['modern']) for r in rows])
def sources():
    yield 'CELEX',np.array([float(r['manuscript'])/3310984 for r in rows]),0
    for w in ['0','0.5']:
        data={r['verb']:r for r in read('results/bnc_counts.csv') if r['mixed_weight']==w}
        freq=np.array([float(data[v]['rate']) for v in names])
        yield 'BNC'+w,freq,(33+17*float(w))/float(data['slink']['denominator'])
def lowest(f):
    return f<(.99*f.min())**(5/6)*(f.max()*10**.001)**(1/6)
def identity(f,target,res):
    a=np.linspace(-5,2,res*141)
    b=np.linspace(-1.6,.6,res*111)[:,None]
    lp=-.5*((b/.6)**2+((a+1.5)/1.5)**2)
    for u,i,j in zip(f[~target],m[~target],n[~target]):
        h=np.exp(a+b*np.log(1000*u))
        if j:lp-=h
        elif i:lp+=-h/4+np.log(-np.expm1(-.75*h))
        else:lp+=np.log(-np.expm1(-h/4))
    lp-=logsumexp(lp)
    h=np.exp(a[:,None]+b[:,:,None]*np.log(1000*f[target]))
    logloss=np.log(-np.expm1(-h))
    logmass=lp[:,:,None]+logloss.sum(2,keepdims=True)-h-logloss
    masses=np.exp(logsumexp(logmass,axis=(0,1)))
    # Separate recurrence for probability of exactly one.
    z=np.exp(lp); one=np.zeros_like(z)
    for survive in np.moveaxis(np.exp(-h),2,0):
        one=one*(1-survive)+z*survive
        z*=1-survive
    assert abs(one.sum()-masses.sum())<1e-11
    c=masses/masses.sum()
    p=c[names[target]=='slink'].item()
    return (one.sum(),p,p*len(c),1+sum(c>p),names[target][c.argmax()])
if __name__=='__main__':
    print('series adjustment grid cohort size P(one) P(slink given one) ratio rank leader')
    for label,f,delta in sources():
        for cohort,t in [('native',lowest(f)),('CELEX',np.array([r['table_bin']=='6' for r in rows]))]:
            if label=='CELEX' and cohort=='CELEX':continue
            assert n[t].sum()==1 and 'slink' in names[t]
            for add in ([0,delta] if delta else [0]):
                adjusted=f+(names=='slink')*add
                assert np.array_equal(lowest(f),lowest(adjusted))
                for res in [1,2]:
                    print(label,int(add!=0),res,cohort,t.sum(),*identity(adjusted,t,res))
