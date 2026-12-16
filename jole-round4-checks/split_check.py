"""Marginalize the two period intercepts by matrix product, retaining the joint slopes."""
from pathlib import Path
import csv,numpy as np
from scipy.special import softmax
root=Path(__file__).resolve().parents[1]
def read(f):
    with (root/f).open() as stream:return list(csv.DictReader(stream))
rows=read('verbs.csv')
labels={r['verb']:r for r in read('historical/cohort_labels.csv')}
assert sum(r['middle']=='1' and r['modern']=='0' and labels[r['verb']]['me_ref']!='N' for r in rows)==47
assert sum(r['assumed_middle']=='1' and r['modern']=='1' for r in rows)==22
for f in ['manuscript','archive']:
    x=np.array([float(r[f]) for r in rows])
    bins=6-np.digitize(x,np.geomspace(.99*x.min(),10**.001*x.max(),7)[1:-1])
    print(f,'assigned',sum(bins==[int(r['table_bin']) for r in rows]))
x=np.log([float(r['manuscript'])/3310.984 for r in rows])
y=np.array([int(r['middle'])+int(r['modern']) for r in rows])
for scale,mid in [(1,1100),(2,1100),(1,1200)]:
    i=np.arange(-140*scale,80*scale+1)
    u=i/(20*scale)
    a=(u[:,None]+u)/2
    d=u-u[:,None]
    valid=((i[:,None]+i)%2==0)&(a>=-5)&(a<=2)&(abs(d)<=4)
    prior=valid*np.exp(-.5*(d*d+((a+1.5)/1.5)**2))
    b=np.linspace(-2.4,1.6,200*scale+1)
    def cond(start,length):
        z=np.zeros((len(u),len(b)))-.5*(b/.6)**2
        for logf,k in zip(x,y):
            if k<start:continue
            h=np.exp(u[:,None]+b*logf)*length/1200
            z+=np.log1p(-np.exp(-h)) if k==start else -h
        return softmax(z,axis=None)
    joint=cond(0,mid-800).T@prior@cond(1,2000-mid)
    joint/=joint.sum()
    steps=np.arange(1-len(b),len(b))
    diff=np.array([joint.trace(offset=k) for k in steps])
    def quant(grid,p):return grid[np.searchsorted(p.cumsum(),[.05,.5,.95])]
    print(mid,scale,quant(b,joint.sum(1)),quant(b,joint.sum(0)),quant(steps/(50*scale),diff))
