from check import *
def read(name):
    with open(out/(name+'.csv')) as f:return list(csv.DictReader(f))
s,d,h=map(read,['scores','derivatives','heldout'])
assert len(s)==21 and len(h)==177*21 and len(d)==17*21
ref=np.load('results/jole-estimates.npy')[:,2,0]
for j,src in enumerate(freq):
    slope=next(float(r['mean']) for r in d if r['series']==src and r['model']=='linear' and r['order']=='1')
    assert abs(slope-ref[j])<.0001
    print(src,slope,ref[j])
for row in s:
    select=lambda r:all(row[k]==r[k] for k in ['series','model','sd'])
    block=list(filter(select,h))
    assert len(set(r['verb'] for r in block))==177
    folds=np.array([[r['fold'+str(j)] for r in block] for j in range(3)])
    if row is s[0]:base=folds
    assert np.array_equal(folds,base)
    l=np.array([[float(r['logp'+str(j)]) for r in block] for j in range(3)])
    assert l.max()<0 and abs(l.sum()/3-float(row['elpd']))<1e-9
    x=np.log(freq[row['series']]/.001)
    X=lambda x,d=0:design(x,row['model'],float(row['sd']),d)
    for k in [1,2]:
        step=.0001
        np.testing.assert_allclose(X(x,k),(X(x+step,k-1)-X(x-step,k-1))/(2*step),atol=1e-8)
    eta=X(x)@np.array([-1.5,-.5]+[.12]*(X(x).shape[1]-2))
    m=np.exp(-np.exp(eta)/4);n=m**4
    np.testing.assert_allclose(np.exp(ll(eta,slice(None))),np.choose(Y.sum(0)-1,[1-m,m-n,n]))
    if row['sd']=='0.08':
        print(row['series'],row['model'],*[round(float(row[k]),3) for k in ['gain','paired_se']])
        for r in filter(select,d):
            if r['order']=='slope difference' or (r['order']=='2' and r['per_million']=='100'):
                print(r['order'],*[round(float(r[k]),3) for k in ['mean','lo','hi']])
print('All matched partitions, probability identities, derivative checks, totals and Table S8 linear comparisons passed.')
