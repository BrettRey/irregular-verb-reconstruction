"""Reproduce the class-level fits and check the published contrasts from saved outputs."""
import csv
from pathlib import Path
import subprocess, sys
import numpy as np
from scipy.optimize import root

base=Path(__file__).resolve().parent
def read(path):
    with (base/path).open(encoding='utf-8') as f:
        return list(csv.DictReader(f))

def regression(x,n,t,short=False):
    rates=[]
    for i,row in enumerate(n):
        use=row>0
        if i==0 and short:
            use[-1]=False
        rates.append(-np.polyfit(t[use],np.log(row[use]),1)[0])
    return np.polyfit(x,np.log(rates),1)[0]

def grouped(x,n,t):
    X=np.column_stack([np.ones(len(x)),x])
    lost=n[:,:-1]-n[:,1:]
    live=n[:,1:]
    def score(b):
        h=np.exp(X@b)[:,None]*np.diff(t)
        return X.T@(h*(lost/np.expm1(h)-live)).sum(1)
    fit=root(score,[-1.,-.5])
    assert fit.success and max(abs(score(fit.x)))<1e-6
    return fit.x[1]

ledger=read('jole-class-counts.csv')
spec=read('results/jole-multiverse.csv')
saved=read('historical/cohort_omissions.csv')
assert len(spec)==18
for source in ['CELEX','BNC0','BNC0.5']:
    rows=[r for r in ledger if r['series']==source]
    assert [sum(int(r[k]) for r in rows) for k in ['800','1100','2000']]==[177,145,98]
    x=np.log([float(r['centre'])*1000 for r in rows[:4]])
    n=np.array([[int(r[k]) for k in ['800','1100','2000']] for r in rows[:4]])
    assert rows[0]['verbs_inferred']=='slink' and n[0,-1]==1
    drop=n.copy()
    drop[0]-=1
    for mid in [1100,1200]:
        t=np.array([0,(mid-800)/1200,1])
        stages=[regression(x,n,t),regression(x,n,t,True),regression(x,drop,t)]
        print(source,mid,'all dates / stop early / then omit slink',np.round(stages,4))
        switch,=[r for r in read('historical/cohort_switch.csv') if r['source']==source and int(r['mid'])==mid]
        np.testing.assert_allclose(stages,[float(switch[k]) for k in ['original','early_with_slink','early_without_slink']],atol=1e-9)
        indiv=[]
        for unit,word in [('full',''),('verb','slink')]:
            item,=[r for r in saved if r['source']==source and int(r['mid'])==mid and r['unit']==unit and r['removed']==word and r['bins']=='5' and r['edges']=='frozen']
            indiv.append(float(item['mean']))
        for method,(a,b) in [('Regression',stages[::2]),('Grouped survival',[grouped(x,y,t) for y in [n,drop]]),('Individual survival',indiv)]:
            row,=[r for r in spec if r['series']==source and int(r['date'])==mid and r['method']==method]
            np.testing.assert_allclose([a,b,b-a,4**(-a)],[float(row[k]) for k in ['with_slink','without_slink','change','multiplier']],atol=1e-6)
print('Figure S4 verified. Individual estimates checked against saved posterior summaries.')
subprocess.run([sys.executable,str(base/'jole-round6-checks/paired.py')],check=True)
scores=read('frequency-shape/scores.csv')
pred=read('frequency-shape/heldout.csv')
for row in scores:
    def values(model,sd):
        records=[r for r in pred if r['series']==row['series'] and r['model']==model and r['sd']==sd]
        assert len(records)==177
        return {(r['verb'],r['fold0'],r['fold1'],r['fold2']):np.mean([float(r['logp'+str(j)]) for j in range(3)]) for r in records}
    a,b=values(row['model'],row['sd']),values('linear','0')
    assert len(a)==177 and a.keys()==b.keys()
    delta=np.array([a[k]-b[k] for k in a])
    np.testing.assert_allclose([delta.sum(),delta.std(ddof=1)*np.sqrt(len(a))],[float(row[k]) for k in ['gain','paired_se']],atol=1e-9)
assert len(scores)==21
print('Table S10 and prior sensitivity checks passed.')
