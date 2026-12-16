"""Independent calculations for One survivor. Run from any directory, no project imports."""
from pathlib import Path
import csv
import numpy as np
from scipy.special import softmax, logsumexp
from scipy.optimize import minimize
D=Path(__file__).resolve().parent
ROOT=D.parent
def read(p):
    with (ROOT/p).open() as f:return list(csv.DictReader(f))
records=read('verbs.csv')
names=np.array([r['verb'] for r in records])
freq=np.array([float(r['manuscript']) for r in records])/3310984
# histories 0=early loss, 1=late loss, 2=survived
obs=np.array([int(r['middle'])+int(r['modern']) for r in records])
assert all(int(r['modern'])<=int(r['middle']) for r in records)
def classes(f):
    edges=np.geomspace(.99*f.min(),f.max()*10**.001,7)
    return np.sqrt(edges[1:]*edges[:-1]),np.digitize(f,edges[1:-1])
cent,b=classes(freq)
assert np.array_equal(6-b,[int(r['table_bin']) for r in records])
def counts(idx,state):
    return np.array([np.bincount(idx[state>=t],minlength=6) for t in range(3)]).T
def reg(c,x,mid=1100,early=False):
    rates=[]
    for j,(o,m,n) in enumerate(c):
        if n==0 or (j==0 and early):rates.append(np.log(o/m)/(mid-800))
        else:
            years=np.array([800,mid,2000],float)
            v=years-years.mean()
            rates.append(-(v@np.log([o,m,n]))/(v@v))
    return np.linalg.lstsq(np.c_[np.ones(len(c)),np.log(x[:len(c)])],np.log(rates),rcond=None)[0][1]
def grid(scale=2):
    a=np.linspace(-5,2,141*scale)[None,:]
    beta=np.linspace(-1.6,.6,111*scale)[:,None]
    return a,beta,-.5*((beta/.6)**2+((a+1.5)/1.5)**2)
def terms(f,y,a,beta,t=.25,delta=0,endpoint=False):
    # Three mutually exclusive probabilities 1-S1, S1-S2 and S2
    for u,state in zip(f,y):
        hazard=np.exp(a+beta*np.log(u*1000))
        first=hazard*t*np.exp(-delta/2)
        total=first+hazard*(1-t)*np.exp(delta/2)
        if state==2:yield -total
        elif endpoint:yield np.log(-np.expm1(-total))
        elif state==0:yield np.log(-np.expm1(-first))
        else:yield -first+np.log(-np.expm1(first-total))
def quant(v,w):return v.ravel()[np.searchsorted(w.cumsum(),[.05,.5,.95])]
def summary(logp):
    p=softmax(logsumexp(logp,axis=1))
    v=np.linspace(-1.6,.6,len(p))
    return np.r_[v@p,quant(v,p),4**(-v@p),quant(4**-v[::-1],p[::-1]),(4**-v)@p]
def fit(f,y,scale=2,**opts):
    a,beta,prior=grid(scale)
    return summary(sum(terms(f,y,a,beta,**opts),prior))
def main():
    print('mean beta, beta q05/50/95, multiplier at mean, multiplier q05/50/95, mean multiplier')
    print('history',np.bincount(obs))
    sets={'CELEX':freq}
    for w in ['0','0.5']:
        rr={r['verb']:float(r['count'])/float(r['denominator']) for r in read('results/bnc_counts.csv') if r['mixed_weight']==w}
        sets['BNC'+w]=np.array([rr[n] for n in names])
    for label,f in sets.items():
        x,i=classes(f)
        c=counts(i,obs)
        rows=[r for r in read(ROOT/'jole-class-counts.csv') if r['series']==label]
        np.testing.assert_allclose(x,[float(r['centre']) for r in rows])
        assert np.array_equal(c,[[int(r[t]) for t in ['800','1100','2000']] for r in rows])
        for k in sorted({4,int(sum(c[:,2]<c[:,0]))}):
            cc=c[:k].copy()
            print(label,k,'full, early',reg(cc,x),reg(cc,x,early=True))
            cc[0]-=1
            print('omit',reg(cc,x))
        print(label,'individual',fit(f,obs))
        keep=names!='slink'
        print('omit',fit(f[keep],obs[keep])[0])
    for label,f in [('centre',cent[b]),('individual',freq)]:
        print('four',label,fit(f[b<4],obs[b<4]))
    print('endpoints',fit(freq,obs,1,endpoint=True))
    print('middle1200',fit(freq,obs,t=1/3))
    print('early/late',reg(counts(b,obs)[:4],cent,1200),reg(counts(b,obs)[:4],cent,1200,True))
    a,v,p=grid()
    contrib=np.array(list(terms(freq,obs,a,v)))
    joint=p+contrib.sum(0)
    result=[]
    for j,n in enumerate(names):
        q=summary(joint-contrib[j])
        keep=names!=n
        result.append([reg(counts(b[keep],obs[keep])[:4],cent),*q[:4]])
    z=np.array(result)
    print('single minima/maxima',z.min(0),z.max(0),'drivers',names[z[:,0].argmax()],names[z[:,1].argmin()])
    print('coverage',sum((z[:,2]<=-.5)&(z[:,4]>=-.5)))
    for pair in [('arise','rise'),('stand','understand'),('drag','draw')]:
        keep=~np.isin(names,pair)
        print(pair,reg(counts(b[keep],obs[keep])[:4],cent),summary(joint-contrib[~keep].sum(0))[0])
    for group in ['become behold forbid forgive withstand','forsake']:
        added=[float(r['celex'])/3310984 for r in read('historical/cohort_candidates.csv') if r['verb'] in group.split()]
        f=np.r_[freq,added]; y=np.r_[obs,np.full(len(added),2)]
        x,i=classes(f)
        print(group,reg(counts(i,y)[:4],x),fit(f,y)[0])
if __name__=='__main__':main()
