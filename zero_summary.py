"""Paired Monte Carlo uncertainty via delta method on same simulated histories."""
from zero_test import OUT,CASES,N,save
import numpy as np
from collections import Counter
METHODS=['published','early','grouped','discard_zero','group','exact4','exact']
PAIRS=[('published','early'),('published','grouped'),('early','grouped'),('discard_zero','grouped'),
       ('grouped','group'),('group','exact4'),('exact4','exact'),('published','exact')]
def stats(e):
    return e.mean(),np.sqrt((e**2).mean())
def se(x):return x.std(ddof=1)/np.sqrt(len(x)) if len(x)>1 else ''
def paired(u,v):
    b,r=stats(u)
    c,s=stats(v)
    return dict(bias_first=b,bias_second=c,bias_gain=b-c,bias_diff_se=se(u-v),
                rmse_first=r,rmse_second=s,rmse_gain=r-s,
                rmse_diff_se=se(u*u/(2*r)-v*v/(2*s)) if r*s else '')
def summarize():
    performance=[];differences=[];failures=[]
    for design in ['center','exact']:
        for j,(beta,a,d) in enumerate(CASES):
            with np.load(OUT/f'zero_{design}_{j}.npz') as raw:data=dict(raw)
            np.testing.assert_allclose(data['truth'],[beta,a,d])
            m,t=data['middle'],data['modern']
            assert len(t)==N
            ok={k:np.isfinite(data[k]) for k in METHODS}
            common=np.logical_and.reduce(list(ok.values()))
            for stratum,which in [('all',t>=0),('zero',t==0),('one',t==1),('many',t>=2),('no_middle',m==0),('zero_after_middle',(m>0)&(t==0))]:
                key=dict(design=design,case=j,beta=beta,alpha=a,period=d,stratum=stratum,total=which.sum(),common=(which&common).sum())
                for k in METHODS:
                    why=Counter(data[k+'_why'][which]) if k+'_why' in data else {}
                    failures.append(dict(**key,method=k,failed=(which&~ok[k]).sum(),
                         missing_middle=why.get('missing_middle',0),flat_rare=why.get('flat_rare',0),
                         flat_other=why.get('flat_other',0),numerical=(which&~ok[k]).sum() if k in ['grouped','discard_zero'] else 0))
                    for name,inc in [('own',which&ok[k]),('common',which&common)]:
                        if not inc.any():continue
                        e=data[k][inc]-beta
                        bias,rmse=stats(e)
                        cover=''
                        if k+'_lo' in data:
                            cover=np.mean((data[k+'_lo'][inc]<=beta+1e-9)&(data[k+'_hi'][inc]>=beta-1e-9))
                        performance.append(dict(**key,method=k,sample=name,n=len(e),bias=bias,rmse=rmse,coverage90=cover))
                for k,l in PAIRS:
                    inc=which&ok[k]&ok[l]
                    if inc.any():
                        differences.append(dict(**key,first=k,second=l,n=inc.sum(),**paired(data[k][inc]-beta,data[l][inc]-beta)))
    save('performance',performance)
    save('paired',differences)
    save('failures',failures)
if __name__=='__main__':summarize()
