"""Repeated-sampling coverage at fixed truths, conditional on OE risk sets.
Same priors and grids as study.posterior. Vectorized log likelihood uses the
three mutually exclusive outcomes. All draws enter, even with empty bins.
Frequency drift uses true exposure frequencies to generate trajectories, then
predictors are measured with adjacent-bin errors. Coverage under drift or
wrong dates measures robustness to misspecification, not calibration under
the fitted model. Individual experiment holds the 177 frequencies fixed.
Period experiment estimates the late minus early log-hazard contrast.

Primary 90% intervals use original grid quantiles. Also interpolate the CDF
linearly inside cells to check grid rounding, particularly with on-grid truth.
MCSE describes finite simulation error, conditional on the design.
"""
import numpy as np
from scipy.special import softmax
from constructed import cases,generate,X,F,save,D,POWER
A=np.linspace(-5,2,141)
B=np.linspace(-1.6,.6,111)
DELTA=np.linspace(-4,4,81)
M=1000
SEED=42117

def likelihood(f,mid,period):
    a=np.linspace(-7,4,221) if period else A
    h=np.exp(a[None,:,None]+B[:,None,None]*np.log(f/.001))
    u=h*((mid-800)/1200)
    v=h*((2000-mid)/1200)
    logfail=lambda z: np.log(-np.expm1(-z))
    if period:
        first=np.concatenate([logfail(u),-u],axis=2)
        second=np.concatenate([logfail(v),-v],axis=2)
        return first.reshape(-1,len(f)*2).T,second.reshape(-1,len(f)*2).T
    return np.concatenate([logfail(u),-u+logfail(v),-u-v],axis=2).reshape(-1,3*len(f)).T

def marginals(y,design,period=False):
    n=len(y)
    old,middle,modern=y.transpose(1,0,2)
    prior=-.5*((B[:,None]/.6)**2+((A+1.5)/1.5)**2)
    if not period:
        categories=np.hstack([old-middle,middle-modern,modern])
        ll=(categories@design).reshape(n,len(B),len(A))
        p=softmax(ll+prior,axis=(1,2))
        return p.sum(2),p.sum(1)
    early=(np.hstack([old-middle,middle])@design[0]).reshape(n,len(B),221)
    late=(np.hstack([middle-modern,modern])@design[1]).reshape(n,len(B),221)
    # One delta increment shifts each period by one .05 grid cell.
    axes=(B,A,DELTA)
    result=[np.empty((n,len(z))) for z in axes]
    win=np.lib.stride_tricks.sliding_window_view
    for i in range(n):
        lp=win(early[i],81,axis=1)[:,:,::-1]+win(late[i],81,axis=1)
        lp+=prior[:,:,None]-.5*DELTA**2
        lp-=lp.max()
        np.exp(lp,out=lp)
        lp/=lp.sum()
        result[0][i]=lp.sum((1,2))
        result[1][i]=lp.sum((0,2))
        result[2][i]=lp.sum((0,1))
    return result

def summary(axis,mass,true):
    cdf=mass.cumsum(1)
    np.testing.assert_allclose(cdf[:,-1],1,atol=1e-9)
    exact=[]; interp=[]
    for q in (.05,.5,.95):
        j=(cdf<q).sum(1)
        k=np.arange(len(j))
        exact.append(axis[j])
        interp.append(axis[j]+(axis[1]-axis[0])*(.5-(cdf[k,j]-q)/mass[k,j]))
    lo,med,hi=exact
    cover=np.mean((lo<=true+1e-10)&(hi>=true-1e-10))
    smooth=np.mean((interp[0]<=true)&(true<=interp[2]))
    err=med-true
    return [true,len(err),med.mean(),err.mean(),err.std(ddof=1)/np.sqrt(len(err)),
            np.sqrt(np.mean(err**2)),cover,np.sqrt(cover*(1-cover)/len(err)),
            smooth,np.mean(hi-lo),np.mean(lo>true+1e-10),np.mean(hi<true-1e-10),
            mass[:,[0,-1]].sum(1).mean()]

def individual(beta,a,delta,mid,n):
    rng=np.random.default_rng([SEED,round(-beta*1000),round(-a*1000),round((delta+2)*100),mid])
    h=np.exp(a)*(F/.001)**beta
    middle=rng.random((n,len(F)))<np.exp(-h*np.exp(-delta/2)*(mid-800)/1200)
    modern=middle & (rng.random(middle.shape)<np.exp(-h*np.exp(delta/2)*(2000-mid)/1200))
    return np.stack([np.ones_like(middle),middle,modern],1).astype(int)

def run():
    rows=[]
    def record(group,scenario,y,design,mid,truth):
        chunks=[marginals(y[i:i+64],design,len(truth)==3) for i in range(0,len(y),64)]
        for name,axis,true,blocks in zip(['beta','a','delta'],[B,A,DELTA],truth,zip(*chunks)):
            rows.append([group,scenario,mid,name,*summary(axis,np.vstack(blocks),true)])
    for mid in (1100,1200):
        design=likelihood(10**X,mid,False)
        for c in cases:
            a=np.log(np.log(10)*1200*10**(D[0,1]-3*POWER))
            y=generate(c)[0][:M]
            record('binned',c.name,y,design,mid,[c.beta,a])
    for mid in (1100,1200):
        design=likelihood(F,mid,False)
        for beta,a in [(-.35,-1.5),(-.5,-1.5),(-.65,-1.5),(-.5,-1.),(-.5,-2.)]:
            y=individual(beta,a,0,1100,M)
            record('individual',f'b{beta}_a{a}',y,design,mid,[beta,a])
        del design
    design=likelihood(F,1100,True)
    for d in (-.6,0,.6):
        y=individual(-.5,-1.5,d,1100,300)
        record('period',f'd{d}',y,design,1100,[-.5,-1.5,d])
    save('bayes_recovery','sample scenario fitted_mid parameter truth n mean_median bias bias_mcse rmse coverage90 coverage_mcse interpolated90 mean_width above below edge_mass',rows)
if __name__=='__main__':run()
