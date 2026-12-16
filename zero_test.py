"""Paired simulation. Run from the project root. No changes to historical inputs."""
from functools import lru_cache
from pathlib import Path
import csv
import numpy as np
from scipy.special import softmax
import bayes_recovery as br
from constructed import X,B,F,OBS

OUT=Path('results')
MID=1100
N=5000
MASK=B<4
CENTRE=10**X
CASES=[(-.5,-1.5,0),(-.35,-1.5,0),(-.65,-1.5,0),(-.5,-1.5,-.6),(-.5,-1.5,.6),(-.5,-1.,0),(-.5,-2.,0)]
Z=np.log(CENTRE[:4]/.001)
def save(name,rows):
    with (OUT/('zero_'+name+'.csv')).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def generate(design,beta,a,d):
    # Paired uniforms across exposure definitions. Preserve the first block
    # of the earlier simulation for the same generating parameters.
    seed=[br.SEED,round(-beta*1000),round(-a*1000),round((d+2)*100),MID]
    h=np.exp(a)*((F if design=='exact' else CENTRE[B])/.001)**beta
    block=300 if d else 1000
    ys=[]
    for i in range(0,N,block):
        rng=np.random.default_rng(seed+([i] if i else []))
        m=rng.random((min(block,N-i),len(F)))<np.exp(-.25*h*np.exp(-d/2))
        t=m & (rng.random(m.shape)<np.exp(-.75*h*np.exp(d/2)))
        ys.append(np.stack([np.ones_like(m),m,t],1))
    return np.vstack(ys).astype(np.int16)

def group(y):
    return y@(B[:,None]==np.arange(4)).astype(np.int16)

def regression(g,always=False):
    g=g.astype(float)
    o,m,t=g.transpose(1,0,2)
    early=t==0
    if always:early[:,0]=True
    time=np.array([800,MID,2000])
    dt=time-time.mean()
    rates=-(dt@np.log(np.maximum(1,g)))/(dt@dt)
    rates=np.where(early,np.log(o/np.maximum(1,m))/(MID-800),rates)
    why=np.select([(m==0).any(1),(o[:,0]==np.where(early[:,0],m[:,0],t[:,0])),
                   (o[:,1:]==np.where(early[:,1:],m[:,1:],t[:,1:])).any(1)],
                   ['missing_middle','flat_rare','flat_other'],default='ok')
    ans=np.full(len(g),np.nan)
    keep=why=='ok'
    z=Z-Z.mean()
    ans[keep]=np.log(rates[keep])@z/(z@z)
    return ans,why

def mle(g,omit=False):
    # Block Newton updates for log rate and exponent. Contributions from
    # losses are log(1-exp(-h)), survivors contribute -h. Never log counts.
    o,m,t=g.transpose(1,0,2)
    loss=np.column_stack([o-m,m-t])
    live=np.column_stack([m,t])
    if omit:
        loss[t[:,0]==0,4]=0
    z=np.tile(Z,2)
    span=np.repeat([.25,.75],4)
    a=np.full(len(g),-1.5)
    b=np.full(len(g),-.5)
    for _ in range(32):
        h=span*np.exp(np.clip(a[:,None]+b[:,None]*z,-35,20))
        v=h*np.exp(-h)/(-np.expm1(-h))
        s=loss*v-live*h
        info=live*h+loss*v*(h+v-1)
        aa=info.sum(1)
        ab=info@z
        bb=info@(z*z)
        da=s.sum(1)
        db=s@z
        det=np.maximum(aa*bb-ab*ab,1e-24)
        u=(bb*da-ab*db)/det
        v=(aa*db-ab*da)/det
        scale=np.maximum(1,np.abs(u)+5*np.abs(v))
        a+=u/scale
        b+=v/scale
        if np.max(np.abs(u)+np.abs(v))<1e-10:break
    b[(np.abs(u)+np.abs(v)>1e-7)|~np.isfinite(b)|(aa*bb-ab*ab<1e-14)]=np.nan
    return b

@lru_cache(None)
def basis(name):
    f={'group':CENTRE[:4],'exact4':F[MASK],'exact':F,'center6':CENTRE}[name]
    h=np.exp(br.A[None,:,None]+br.B[:,None,None]*np.log(f/.001))
    u,v=.25*h,.75*h
    early,late=np.log(-np.expm1(-u)),np.log(-np.expm1(-v))
    # Subtract baseline log survival through both periods.
    risk={'group':OBS[0,:4],'center6':OBS[0]}.get(name,np.ones(len(f)))
    return np.ascontiguousarray(np.concatenate([early+h,late+v],2).reshape(-1,2*len(f)).T),-(h@risk)

def bayes(y,name):
    design,baseline=basis(name)
    o,m,t=y.transpose(1,0,2)
    assert np.all(o=={'group':OBS[0,:4],'center6':OBS[0]}.get(name,1))
    features=np.column_stack([o-m,m-t]).astype(float)
    prior=-.5*((br.B[:,None]/.6)**2+((br.A+1.5)/1.5)**2)
    ans=[]
    for i in range(0,len(y),128):
        ll=(features[i:i+128]@design).reshape(-1,len(br.B),len(br.A))+baseline
        mass=softmax(ll+prior,axis=(1,2)).sum(2)
        cdf=mass.cumsum(1)
        ans.append(np.column_stack([mass@br.B,*[br.B[(cdf<q).sum(1)] for q in (.05,.95)]]))
    return np.vstack(ans)

def run():
    for gen in ('center','exact'):
        for j,(beta,a,d) in enumerate(CASES):
            y=generate(gen,beta,a,d)
            g=group(y)
            out={'middle':g[:,1,0],'modern':g[:,2,0]}
            for method in ['published','early']:
                out[method],out[method+'_why']=regression(g,method=='early')
            out['grouped']=mle(g)
            out['discard_zero']=mle(g,True)
            for method,v in [('group',g),('exact4',y[:,:,MASK]),('exact',y)]:
                out[method],out[method+'_lo'],out[method+'_hi']=bayes(v,method).T
            np.savez_compressed(OUT/f'zero_{gen}_{j}.npz',**out,truth=[beta,a,d])
            print(gen,j,np.isfinite(out['grouped']).sum(),flush=True)
if __name__=='__main__':run()
