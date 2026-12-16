"""Check every within-group rank against raw frequency. Equality of count
receives equal rank. Use exact frequencies and original prior grid."""
from pathlib import Path
import csv
import numpy as np
from scipy.special import logsumexp
root=Path(__file__).resolve().parents[1]
def read(f):
    with (root/f).open() as s:return list(csv.DictReader(s))
verbs=read('verbs.csv')
bnc=read('results/bnc_counts.csv')
key=np.array([r['verb'] for r in verbs])
y=np.array([int(r['middle'])+int(r['modern']) for r in verbs])
original=np.array([int(r['table_bin'])==6 for r in verbs])
def calculate(f,t):
    a=np.linspace(-5,2,141)
    b=np.linspace(-1.6,.6,111)[:,None]
    L=-.5*((b/.6)**2+((a+1.5)/1.5)**2)
    candidates=[]
    for u,k,held in zip(f,y,t):
        h=np.exp(a)*(1000*u)**b
        if held:candidates.append(h)
        elif k==0:L+=np.log(-np.expm1(-h/4))
        elif k==1:L+=np.log(-np.expm1(-.75*h))-h/4
        else:L-=h
    L-=logsumexp(L)
    h=np.stack(candidates)
    terms=np.log(-np.expm1(-h))
    LL=L+terms.sum(0)
    p=np.exp(np.array([logsumexp(LL-hh-tt) for hh,tt in zip(h,terms)]))
    p/=p.sum()
    for j,u in enumerate(f[t]):
        assert (p>p[j]+1e-12).sum()==(f[t]>u).sum()
    pos=np.exp(logsumexp(L[b[:,0]>=0]))
    i=np.flatnonzero(key[t]=='slink').item()
    return len(p),1+int((f[t]>f[t][i]).sum()),round(p[i],6),pos
print('series extra target n frequency_rank_slink conditional_probability mass_nonnegative_beta')
print('CELEX 0 CELEX',*calculate(np.array([int(r['manuscript'])/3310984 for r in verbs]),original))
for w in ['0','0.5']:
    rows={r['verb']:r for r in bnc if r['mixed_weight']==w}
    for extra in [0,33+float(w)*17]:
        f=np.array([(float(rows[k]['count'])+extra*(k=='slink'))/float(rows[k]['denominator']) for k in key])
        for group,t in [('CELEX',original),('own',np.array([rows[k]['bin']=='6' for k in key]))]:
            print('BNC'+w,extra,group,*calculate(f,t))
