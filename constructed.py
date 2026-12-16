"""Constructed histories for all eight estimates. Run from the seed directory.

Compare study.py and reconstruction_grid.py. Time, hazard and frequencies have
the same units. Seed sequences are fixed. Counts are nested Poisson thinnings.
Selection and membership are powers of f/fmax. Changing either by the same
amount gives the same observable law. Use paired draws for that identity.
Class share changes allocation only and never affects survival. Drift is a
proxy error moving whole trajectories one bin each way with probability d,
blocking moves past the ends. Curvature raises the original curved multiplier
to the stated power. Curved truths have no unique slope. Report a descriptive
projection on each fitted window, never an ancestral slope bias in that case.

All scenarios except the unscaled fitted surface have expected OE size 177.
Keep the original fitted log10 decay rate at f=.001 when varying its exponent.
Terms below 0 counts are never fabricated. As in the original code, modern
zero permits early two-point decay, but every ancestral fit needs positive
counts in its included cells. Fit failures are classified in priority order.
Quantiles are sampling distributions conditional on success, not intervals
from a fit. Common rows compare the same cases in all eight specifications.
"""
from dataclasses import dataclass
from itertools import product
import numpy as np
from study import F,Y,T,bins,counts,fit,save

X,B=bins(F)
OBS=counts(Y,B)
D,R,L,AGE,_,P=fit(OBS[None],X)
POWER=D[0,0]
N=10000
SEED=72931
@dataclass(frozen=True)
class Case:
    name:str
    member:float=0
    retention:float=0
    drift:float=0
    curve:float=0
    share:float=.5
    beta:float=POWER
    mid:int=1100
    age:float=T[9]

cases=[Case('uniform'),Case('class',share=.9),Case('membership',member=.15),
       Case('lexical',retention=.15),Case('drift',drift=.15),Case('curved',curve=1),
       Case('five_bin_model',age=2000),Case('square_root',beta=-.5),
       Case('date1200',mid=1200),Case('class70',share=.7),Case('class100',share=1)]
# Follow-up after the gap differed between the uniform and fitted surfaces.
# Hold the -.75 slope fixed and vary the generating origin across the grid.
cases.extend(Case(f'origin_{i}',age=T[i]) for i in (0,5,14,19))
for v in (.075,.30):
    cases.extend([Case(f'membership_{v}',member=v),Case(f'lexical_{v}',retention=v),
                  Case(f'drift_{v}',drift=v)])
for v in (.25,.5,.75):
    cases.append(Case(f'curve_{v}',curve=v))
for v in (-.35,-.65):
    cases.append(Case(f'decay_{v}',beta=v))
for s,d in product((.075,.15,.30),(.075,.15,.30)):
    cases.append(Case(f'joint_{s}_{d}',retention=s,drift=d))
assert len({c.name for c in cases})==len(cases)

def truth(c):
    rate=10**(D[0,1]-3*POWER+c.beta*(X+3))
    logshape=(-.75+c.member)*(X-X.max())+c.curve*np.log10([.1,.35,1,1,.5,.2])
    mu=10**(logshape+c.retention*(X-X.max())-(c.age+800)*rate)
    mu*=177/mu.sum()
    if c.name=='five_bin_model':
        logshape=np.polyval(L[0],X)
        mu=10**P[0,0]
    return rate,logshape,mu

def generate(c):
    rate,shape,mu=truth(c)
    # Pair equivalent mechanisms and reuse unshifted counts across drift levels.
    seed=[SEED,round((c.member+c.retention)*1000),round(c.curve*100),
          round(-c.beta*100000),c.mid,round(c.age)]
    rng=np.random.default_rng(seed)
    old=rng.poisson(mu,(N,6))
    middle=rng.binomial(old,10**(-rate*(c.mid-800)))
    modern=rng.binomial(middle,10**(-rate*(2000-c.mid)))
    cohorts=np.stack([old-middle,middle-modern,modern],1)
    preferred=np.random.default_rng(seed+[49]).binomial(cohorts,c.share)
    fraction=preferred.sum()/old.sum()
    moved=0.0
    if c.drift:
        d=c.drift
        left=rng.binomial(cohorts,d)
        right=rng.binomial(cohorts-left,d/(1-d))
        left[:,:,0]=right[:,:,-1]=0
        moved=(left.sum()+right.sum())/old.sum()
        cohorts+=np.roll(left,-1,2)+np.roll(right,1,2)-left-right
    y=cohorts[:,::-1].cumsum(1)[:,::-1]
    assert np.all(cohorts>=0) and np.array_equal(y.sum(2),np.stack([old,middle,modern],1).sum(2))
    return y,fraction,moved

def admissible(y,skip):
    old,middle,modern=y.transpose(1,0,2)
    empty=(modern[:,skip:]==0).any(1)
    missing=(middle[:,:4]==0).any(1)
    no_decay=(old[:,:4]<=np.where(modern[:,:4]>0,modern[:,:4],middle[:,:4])).any(1)
    return np.select([empty,missing,no_decay],[1,2,3],default=0)

def estimate(y,mid,fixed,skip):
    time=np.array([800,mid,2000])
    ly=np.log10(np.maximum(1,y))  # excluded zero overwritten in decay below
    dt=time-time.mean()
    rates=-(dt@ly)[:,:4]/(dt@dt)
    early=(ly[:,0,:4]-ly[:,1,:4])/(mid-800)
    rates=np.where(y[:,2,:4]==0,early,rates)
    assert (rates>0).all()
    lograte=np.log10(rates)
    dx=X[:4]-X[:4].mean()
    beta=np.full(len(y),-.5) if fixed else lograte@dx/(dx@dx)
    rate=10**(lograte.mean(1)[:,None]+beta[:,None]*(X-X[:4].mean()))
    # Linear projection commutes with back-extrapolation. Residual is affine in age.
    x=X[skip:]-X[skip:].mean()
    def project(a):
        z=a[:,skip:]
        slope=z@x/(x@x)
        return slope,z-z.mean(1)[:,None]-slope[:,None]*x
    b0,e0=project(ly.mean(1)+time.mean()*rate)
    b1,e1=project(rate)
    errors=((e0[:,None,:]+T[None,:,None]*e1[:,None,:])**2).sum(2)
    age=T[errors.argmin(1)]
    return np.column_stack([b0+age*b1,beta,-age])

def run():
    rows=[]; configs=[]; contrasts=[]
    for c in cases:
        y,share,moved=generate(c)
        rate,shape,mu=truth(c)
        configs.append([*vars(c).values(),share,moved,*mu])
        flags={s:admissible(y,s) for s in [0,1]}
        common=flags[0]==0
        assert (flags[1][common]==0).all()
        for mid,fixed in product((1100,1200),(False,True)):
            pair=[]
            for skip in (1,0):
                valid=flags[skip]==0
                est=np.full((N,3),np.nan)
                est[valid]=estimate(y[valid],mid,fixed,skip)
                assert np.isfinite(est[valid]).all()
                pair.append(est[common,0])
                target=np.polyfit(X[skip:],shape[skip:],1)[0]
                slope,beta,date=est[valid].T
                failures=np.bincount(flags[skip],minlength=4)
                if not valid.any():
                    rows.append([c.name,mid,'fixed' if fixed else 'estimated',6-skip,N,
                                 *failures,target,*(['']*13),0,''])
                    continue
                rows.append([c.name,mid,'fixed' if fixed else 'estimated',6-skip,N,*failures,
                    target,*np.quantile(slope,[.05,.5,.95]),slope.mean(),
                    '' if c.curve else slope.mean()-target,
                    '' if c.curve else np.sqrt(np.mean((slope-target)**2)),
                    beta.mean(),'' if fixed else beta.mean()-c.beta,
                    np.median(date),date.mean()+c.age,np.mean(date==-2000),np.mean(date==0),
                    np.mean(abs(slope+.75)<=.05),common.sum(),np.median(est[common,0]) if common.any() else ""])
            diff=pair[1]-pair[0]
            observed_gap=estimate(OBS[None],mid,fixed,0)[0,0]-estimate(OBS[None],mid,fixed,1)[0,0]
            if not len(diff):
                contrasts.append([c.name,mid,'fixed' if fixed else 'estimated',0,'','','','',observed_gap,''])
                continue
            contrasts.append([c.name,mid,'fixed' if fixed else 'estimated',len(diff),
                              *np.quantile(diff,[.05,.5,.95]),np.mean(diff>0),observed_gap,np.mean(diff>=observed_gap)])
    save('synthetic_design','scenario membership retention drift curvature class_share beta mid age realized_share moved_fraction mu6 mu5 mu4 mu3 mu2 mu1',configs)
    save('synthetic_grid','scenario mid decay bins total usable empty_included missing_early no_decay target_projection slope05 slope50 slope95 slope_mean slope_bias slope_rmse beta_mean beta_bias date50 date_bias oldest newest within005 common common_slope50',rows)
    save('synthetic_paired','scenario mid decay common six_minus_five05 median q95 fraction_positive english_gap fraction_ge_english',contrasts)
if __name__=='__main__':run()
