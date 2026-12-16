"""Independent check of period ratios by scrambled Sobol importance sampling.
Sum over the number of uncited late losses by polynomial recursion and beta integrals."""
import csv
from pathlib import Path
import numpy as np
from scipy.special import ndtri,betaln,softmax
from scipy.stats import qmc
root=Path(__file__).resolve().parents[1]
with (root/'verbs.csv').open() as stream:records=list(csv.DictReader(stream))
def estimate(mid,pooled,seed):
    sd=np.array([.47,.18,.85])
    z=ndtri(qmc.Sobol(3,scramble=True,seed=seed).random_base2(17))
    a,b,d=(z*sd+[-1.25,-.5,1]).T
    a-=.4+.4*d
    good=(a>=-5)&(a<=2)&(b>=-1.6)&(b<=.6)&(abs(d)<=4)
    weight=.5*((z*z).sum(axis=1)-((a+1.5)/1.5)**2-(b/.6)**2-d*d)
    weight[~good]=-np.inf
    for k in (['all'] if pooled else list('123456')):
        poly=[np.ones(len(a))]
        yes=no=1
        for r in records:
            if k!='all' and r['table_bin']!=k:continue
            annual=np.exp(a)*(int(r['manuscript'])/3310.984)**b/1200
            p=np.exp(-annual*(mid-800)*np.exp(-d/2))
            t=np.exp(-annual*(2000-mid)*np.exp(d/2))
            if r['middle']=='1':
                no+=int(r['assumed_middle'])
                yes+=1-int(r['assumed_middle'])
                weight+=np.log(p)+np.log(t if r['modern']=='1' else 1-t)
            else:
                poly=[c*(1-p)+u*p*(1-t) for c,u in zip(poly+[0],[0]+poly)]
        if len(poly)>1:
            weight+=np.log(sum(v*np.exp(betaln(yes,no+j)-betaln(yes,no)) for j,v in enumerate(poly)))
    idx=d.argsort()
    w=softmax(weight[idx])
    print(mid,pooled,seed,np.interp([.05,.5,.95],w.cumsum(),np.exp(d[idx])),flush=True)
for year in [1100,1200]:
    for pooled in [False,True]:
        for seed in [110,111]:estimate(year,pooled,seed)
