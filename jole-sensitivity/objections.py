"""Conditional diagnostics for objections. No changes to manuscript classifications."""
from independent import *
from collections import Counter
print('illustrative recodings, beta regression, individual beta mean, multiplier with 90% limits')
for words in ['dive','dig dive strew','sow strew swell','dig dive sow strew swell']:
    hit=np.isin(names,words.split())
    assert hit.sum()==len(words.split()) and (obs[hit]==2).all()
    for state in ('exclude',0,1):
        keep=~hit if state=='exclude' else np.ones(len(obs),bool)
        y=obs.copy()
        if state!='exclude':y[hit]=state
        beta=reg(counts(b[keep],y[keep])[:4],cent)
        q=fit(freq[keep],y[keep])
        print(words,state,round(beta,6),q[[0,4,5,7]])
labels={r['verb']:r for r in read('historical/cohort_labels.csv')}
assert all((int(labels[w]['middle']),int(labels[w]['modern']))==(int(s>0),int(s==2)) for w,s in zip(names,obs))
for j in range(6):
    mask=(b==j)&(obs==0)
    print('ME losses original class',6-j,Counter(labels[n]['me_ref'] for n in names[mask]),' '.join(names[mask]))
print('broad labels',Counter(labels[n]['class_set'] for n in names))
# Terms for a loss whose time is known only to be between the outer dates.
# This relaxes the early label without pretending all late losses are unknown.
a,v,p=grid()
partial=sum(terms(freq[obs>0],obs[obs>0],a,v),p)
partial=sum(terms(freq[obs==0],obs[obs==0],a,v,endpoint=True),partial)
print('32 timing labels treated as unknown (diagnostic only)',summary(partial))
print('all timing withheld',fit(freq,obs,endpoint=True))
# Matched, late-period panel, following published local frequency diagnostics.
panel={r['verb']:r for r in read('results/period_counts.csv')}
matched=[r for r in records if r['verb'] in panel and r['middle']=='1']
modern=np.array([int(r['modern']) for r in matched])
print('late panel',len(matched),sum(modern==0))
for key in ('celex','me'):
    f=np.array([float(panel[r['verb']][key]) for r in matched])+(.5 if key=='me' else 0.)
    av=np.linspace(-10,3,131)
    bv=np.linspace(-2.4,1.6,201)
    def marginal(bet):
        h=np.exp(av[:,None]+bet*(np.log(f)-np.log(f).mean()))
        likelihood=np.where(modern==1,-h,np.log(-np.expm1(-h))).sum(axis=1)
        return logsumexp(likelihood-.5*((av+2)/2)**2)-.5*(bet/.6)**2
    weights=softmax([marginal(g) for g in bv])
    print(key,'zeros',sum(f==.5),quant(bv,weights))
# Posterior predictive masses for each unique survivor, direct sums.
for label,f in [('individual',freq),('centre',cent[b])]:
    a,v,p=grid(1)
    train=b>0
    w=softmax(sum(terms(f[train],obs[train],a,v),p),axis=None)
    q=np.array([np.exp(-np.exp(a+v*np.log(u*1000))) for u in f[~train]])
    none=np.sum(w*np.prod(1-q,axis=0))
    mass=np.array([np.sum(w*s*np.prod(1-np.delete(q,i,axis=0),axis=0)) for i,s in enumerate(q)])
    cond=mass/mass.sum()
    print(label,'P0 P1',none,mass.sum())
    i=np.nonzero(names[~train]=='slink')[0][0]
    print('slink',cond[i],'ratio vs equal',cond[i]*len(cond),'rank',1+sum(cond>cond[i]))
    if label=='individual':print(sorted(zip(cond.tolist(),names[~train].tolist()),reverse=True))
