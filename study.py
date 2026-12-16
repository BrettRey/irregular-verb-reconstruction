"""Local replication and simulation. Arrays run rare to frequent, Old to Modern.

Run from this directory with Python 3, NumPy and SciPy. Run verify.py next.
plot.py uses Matplotlib. The 177-row verbs.csv is sufficient for all three.
Optional extract.py regenerates it from four originals with pdftotext. Supply
manuscript PDF, supplement PDF, TXT and ZIP paths in that order. Compare hashes
with sources.sha256 before regenerating. No downloaded Python is run.

Source: Lieberman et al. (2007), Nature 449, 713–716, doi:10.1038/nature06137.
Manuscript Table 1 and appended verb table (PDF pp. 17 and 25–28), supplement
S1–S5 and tables 1–7, data and code supplements. Counts refer to the selected
cohort of attested Old English irregulars still in the modern lexicon. Zeros
are treated as regularization, with no reversals. 22 Middle states are inferred
under that assumption. Endpoint analysis drops the Middle observation entirely.

Output dictionary (results/*.csv)
---------------------------------
bins, counts, fits, profile: Table numbering 6 rarest to 1 commonest. Use
log-spaced edges from the script, not literal decade labels. Decay uses four
rare bins. The ancestral regression uses five or six. Each line uses its own
minimizing origin on the original grid, unlike fitBestZipf's final-index return.
Predictions are evaluated at observed centres before the display floor of one.
Figure 3 in the manuscript shows a surface and points, not exact numeric values.
These are computed estimates, not digitized values. Origin uses signed years.

recovery, simulated_old, class_check, refit_check: illustrative stress tests.
Hold manuscript centres and estimated decay fixed for generation. Refit both
regressions on each simulated table. No attempt to estimate the actual number
of extinct verbs. Let u be frequency divided by the highest centre. Independent
Poisson candidate means proportional to u^(-.75), thinned by membership, lexical
retention and pre-800 irregular survival. Normalize to expected OE total 177
except for five_bin_model, which uses the fitted surface including its scale.
Origin is grid point -947.37 except for that model (-2000). Synthetic classes
are equally common at each frequency. Conditional on membership, the preferred
class has share .5 or .9 (e.g. inclusion probabilities .2/.2 or .36/.04).
The same survival process applies to both. Paired totals therefore coincide
exactly by construction. English historical classes are unavailable here.
Membership and lexical scenarios multiply one of the two probabilities by
u^.15. This gives equal observable laws despite different ancestral slopes.
Drift moves trajectories one observed bin each way with probability .15 per
direction, blocking moves outside the range. This tests proxy error, not a
fitted historical process. Curved weights are arbitrary stress parameters.

Offset zero uses the archived two-point fallback when Modern is zero. A missing
positive count in an included log fit or no estimable decay excludes a draw.
any_zero and any_no_loss are overlapping diagnostics, not exclusion totals.
Offset .5 adds a half count everywhere as sensitivity only. Summary quantiles
and fractions condition on usable fits. Proximity to -.75 is descriptive.
Refit checks compare rare counts minus model means after re-estimation, with
period 0/1/2 for Old/Middle/Modern. The rare bin informs decay in both fits.

posterior and predictive: conditional on Old membership and modern frequency.
Independent irreversible transitions. Survival over duration t has probability
exp(-t/1200 * exp(a +/- delta/2) * (frequency/.001)^beta), minus for the first
interval. Independent normal priors a ~ N(-1.5,1.5^2), beta ~ N(0,.6^2), delta
zero or N(0,sd^2) with sd 1 or 2. Finite grids restrict prior support. Edge
columns give posterior mass at grid endpoints (zero for fixed parameters).
Fine doubles grid resolution. Predictive draws reuse the observed frequencies
and the original manuscript bin assignments for comparison, even in the archive
sensitivity. Bin 0 is the total. These are in-sample checks. No correction for
unknown documentation errors, selective lexical loss or historical frequencies
is identified from the 177. Intervals use the 5th and 95th percentiles.
"""
import csv
from pathlib import Path
import numpy as np
from scipy.special import softmax

OUT = Path('results')
OUT.mkdir(exist_ok=True)
N = 10000
D = np.genfromtxt('verbs.csv',delimiter=',',names=True,dtype=None,encoding='utf8')
T = np.linspace(0,2000,20)
F = D['manuscript']/3310984
Y = np.array([np.ones(len(D),int),D['middle'],D['modern']])
assert list(Y.sum(1))==[177,145,98] and D['assumed_middle'].sum()==22

def save(name, header, rows):
    with (OUT/(name+'.csv')).open('w') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(header.split())
        writer.writerows(rows)

def bins(f):
    edges=np.linspace(np.log10(f.min()*.99),np.log10(f.max())+.001,7)
    return (edges[1:]+edges[:-1])/2,np.searchsorted(edges,np.log10(f))-1

def counts(y,b):
    return y @ (b[:,None]==np.arange(6)).astype(int)

def fit(y,x,mid=1100,skip=1,offset=0):
    """Vectorized port of the two regressions. Reject undefined logs explicitly."""
    years=np.array([800,mid,2000])
    # Modern zeros permit an earlier two-point decay fit in the original,
    # but fitBestZipf takes log of every included cell.
    logy=np.log10(np.where(y+offset>0,y+offset,1))
    dt=years-years.mean()
    rates=-(dt@logy)[...,:4]/(dt@dt)
    if offset==0:
        early=(logy[:,0,:4]-logy[:,1,:4])/(mid-800)
        rates=np.where(y[:,2,:4]==0,early,rates)
    assert np.all(rates>0)
    design=np.column_stack([x,np.ones(6)])
    decay=np.log10(rates)@np.linalg.pinv(design[:4]).T
    r=10**(decay@design.T)
    z=logy.mean(1)[:,None,:]+(years.mean()+T[:,None])*r[:,None,:]
    coef=z[:,:,skip:]@np.linalg.pinv(design[skip:]).T
    err=np.linalg.norm((coef@design.T-z)[:,:,skip:],axis=2)
    k=err.argmin(1)
    best=coef[np.arange(len(y)),k]
    logpred=(best@design.T)[:,None,:]-(years[:,None]+T[k,None,None])*r[:,None,:]
    return decay,r,best,T[k],err,logpred

def reproduce():
    assignments=[]
    profiles=[]
    fits=[]
    estimates=[]
    for name,f in [('manuscript',F),('archive',D['archive']/1775933),('supplement',D['supplement'])]:
        x,b=bins(f)
        assignments.append(6-b)
        y=counts(Y,b)
        for mid in [1100,1200]:
            for skip in [1,0]:
                dec,r,line,t,err,p=fit(y[None],x,mid,skip)
                key=[name,mid,6-skip]
                fits.append(key+[sum(6-b==D['table_bin']),dec[0,0],line[0,0],-t[0],err.min()])
                profiles.extend(key+[-age,e] for age,e in zip(T,err[0]))
                for j in range(6):
                    estimates.append(key+[6-j,10**x[j],*y[:,j],*10**p[0,:,j]])
    assert [sum(a==D['table_bin']) for a in assignments]==[177,153,177]
    save('bins','verb table manuscript archive supplement',zip(D['verb'],D['table_bin'],*assignments))
    head='source middle_year fitted_bins '
    save('fits',head+'matches decay_exponent ancestor_slope origin_year log10_residual_norm',fits)
    save('profile',head+'origin_year log10_residual_norm',profiles)
    save('counts',head+'bin center old middle modern fitted_old fitted_middle fitted_modern',estimates)

def quant(v):
    return np.quantile(v,[.05,.5,.95])

def recovery(x,y,rng):
    """Poisson thinning by bin, conditional on expected OE sample size.
    Unobserved pre-OE and lexical losses integrate out analytically."""
    dec,r,_,_,_,_=fit(y[None],x)
    rate=r[0]
    age=T[9]
    _,_,ref,_,_,pred=fit(y[None],x)
    assert np.isclose(ref[0,0],-.7098572861)
    assert np.allclose(10**pred[0,:,0],[2.39856,1.13060,.11841],atol=.00001)
    rel=10**(x-x.max())
    rows=[]
    histories=[]
    checks=[]
    for name,beta,lex,drift in [('uniform',-.75,0,0),('class',-.75,0,0),
            ('membership',-.60,0,0),('lexical',-.75,.15,0),
            ('drift',-.75,0,.15),('curved',-.75,0,0),('five_bin_model',ref[0,0],0,0)]:
        elapsed=2000 if name=='five_bin_model' else age
        shape=rel**beta
        if name=='curved':
            shape*=np.array([.1,.35,1,1,.5,.2])
        mu=shape*rel**lex*10**(-rate*(elapsed+800))
        if name=='five_bin_model':
            mu=10**pred[0,0]
        else:
            mu*=177/mu.sum()
        # Class case reuses identical draws under a different allocation of identities.
        if name=='class':
            # Two equally abundant hypothetical phonological classes.
            # Independent class labels can be allocated after thinning when
            # survival is class-blind. Split distinct loss cohorts only once.
            labels=np.random.default_rng(2009)
            cohorts=np.stack([baseline[:,0]-baseline[:,1],
                              baseline[:,1]-baseline[:,2],baseline[:,2]],1)
            shares=[]
            for share in [.5,.9]:
                preferred=labels.binomial(cohorts,share)
                other=cohorts-preferred
                sim=(preferred+other)[:,::-1].cumsum(1)[:,::-1]
                assert np.array_equal(sim,baseline)
                shares.append([share,preferred.sum()/cohorts.sum(),np.max(abs(sim-baseline))])
            save('class_check','target_share observed_old_share max_count_difference',shares)
        else:
            old=rng.poisson(mu,(N,6))
            middle=rng.binomial(old,10**(-300*rate))
            modern=rng.binomial(middle,10**(-900*rate))
            sim=np.stack([old,middle,modern],1)
        if name=='uniform':
            baseline=sim.copy()
        if name=='membership':
            membership_mu=mu.copy()
        if name=='lexical':
            np.testing.assert_allclose(mu,membership_mu,rtol=1e-12)
        if drift:
            # Move whole trajectories, preserving historical nesting.
            strata=np.stack([old-middle,middle-modern,modern],1)
            left=rng.binomial(strata,drift)
            right=rng.binomial(strata-left,drift/(1-drift))
            left[:,:,0]=right[:,:,-1]=0
            strata+=np.roll(left,-1,2)+np.roll(right,1,2)-left-right
            sim=strata[:,::-1].cumsum(1)[:,::-1]
        assert (np.diff(sim,axis=1)<=0).all()
        histories.append([name,*mu,*np.mean(sim[:,0],0)])
        pos=(sim.min((1,2))>0)
        loss=np.where(sim[:,2,:4]==0,sim[:,0,:4]>sim[:,1,:4],
                      sim[:,0,:4]>sim[:,2,:4]).all(1)
        for offset in [0,.5]:
            for skip in [1,0]:
                if offset:
                    valid=(sim[:,0,:4]>sim[:,2,:4]).all(1)
                else:
                    valid=loss & (sim[:,:,skip:].min((1,2))>0) & (sim[:,1,0]>0)
                d,_,line,t,err,p=fit(sim[valid],x,skip=skip,offset=offset)
                slope=line[:,0]
                rows.append([name,offset,6-skip,N,(~pos).sum(),(~(sim[:,0,:4]>sim[:,2,:4]).all(1)).sum(),valid.sum(),
                    *quant(slope),*quant(d[:,0]),*quant(-t),np.mean(t==2000),
                    np.mean(slope<=-.75),np.mean(abs(slope+.75)<=.05)])
                if name=='five_bin_model' and skip==1:
                    obs=fit(y[None],x,offset=offset)[-1][0]
                    for j in range(3):
                        diff=sim[valid,j,0]-10**p[:,j,0]
                        checks.append([offset,j,len(diff),y[j,0]-10**obs[j,0],*quant(diff)])
    save('recovery','scenario offset bins total any_zero any_no_loss usable slope05 slope50 slope95 decay05 decay50 decay95 origin05 origin50 origin95 boundary_fraction le_minus075 within005_of_minus075',rows)
    save('simulated_old','scenario '+' '.join(f'{s}{i}' for s in ['expected_pre_drift','mean_observed'] for i in range(6,0,-1)),histories)
    save('refit_check','offset period usable observed_minus_fit simulated05 simulated50 simulated95',checks)

def posterior(f,mid,sd=0,res=1,endpoint=False,fixed=False):
    """Discrete quadrature. Hazard per 1200 years at f=.001 is exp(a).
    Period log hazards share a, with a normal contrast of SD sd."""
    a=np.linspace(-5,2,141*res)
    b=np.array([-.5]) if fixed else np.linspace(-1.6,.6,111*res)
    delta=np.linspace(-4,4,81*res) if sd else np.array([0.])
    z=np.log(f/.001)
    # Sum log survival for survivors and log failure for losses, independently
    # for each interval. Evaluate on a common log-rate grid, then shift.
    grid=np.linspace(-7,4,221*res)
    def interval(at_risk,live,span,shift):
        lost=at_risk & ~live
        hazard=np.exp(b[:,None]*z)*span/1200
        ll=-np.exp(grid[:,None]) * hazard[:,live].sum(1)
        for h in hazard[:,lost].T:
            ll+=np.log(-np.expm1(-np.exp(grid[:,None])*h))
        points=a[:,None]+shift
        return np.stack([np.interp(points,grid,col) for col in ll.T])
    m,n=Y[1:].astype(bool)
    start=np.ones(len(m),bool)
    if endpoint:
        logp=interval(start,n,1200,0)
    else:
        logp=interval(start,m,mid-800,-delta/2)+interval(m,n,2000-mid,delta/2)
    logp-=.5*((a[None,:,None]+1.5)/1.5)**2
    logp-=.5*(b[:,None,None]/.6)**2
    if sd:
        logp-=.5*(delta/sd)**2
    prob=softmax(logp,axis=None)
    assert abs(prob.sum()-1)<1e-9
    return (b,a,delta),prob

def predict(x,b,rng):
    summaries=[]
    checks=[]
    observed=counts(Y,b)
    for name,f,mid,sd,res,end,fixed in [
        ('individual',F,1100,0,1,False,False),
        ('fine',F,1100,0,2,False,False),
        ('fixed',F,1100,0,1,False,True),
        ('period',F,1100,1,1,False,False),
        ('period_wide',F,1100,2,1,False,False),
        ('period1200',F,1200,1,1,False,False),
        ('endpoint',F,1100,0,1,True,False),
        ('bin_centres',10**x[b],1100,0,1,False,False),
        ('archive',D['archive']/1775933,1100,0,1,False,False)]:
        axes,p=posterior(f,mid,sd,res,end,fixed)
        sample=np.unravel_index(rng.choice(p.size,N,p=p.ravel()),p.shape)
        beta,a,d=[v[i] for v,i in zip(axes,sample)]
        row=[name]
        for j,vals in enumerate(axes):
            mass=p.sum(axis=tuple(k for k in range(3) if k!=j))
            row.extend(vals[np.searchsorted(mass.cumsum(),[.05,.5,.95])])
            row.append(mass[[0,-1]].sum() if len(vals)>1 else 0)
        summaries.append(row)
        h=np.exp(a[:,None]+beta[:,None]*np.log(f/.001))
        survive=np.exp(-h*np.exp(-d[:,None]/2)*(mid-800)/1200)
        m=rng.random(h.shape)<survive
        modern=m & (rng.random(h.shape)<np.exp(-h*np.exp(d[:,None]/2)*(2000-mid)/1200))
        for k,live in enumerate([m,modern],1):
            if k==1 and end:
                continue
            sims=counts(live,b)
            for j in range(7):
                values=sims[:,j] if j<6 else sims.sum(1)
                obs=observed[k,j] if j<6 else observed[k].sum()
                checks.append([name,k,6-j,obs,*quant(values),np.mean(values<=obs),np.mean(values>=obs)])
    save('posterior','model beta05 beta50 beta95 beta_edge a05 a50 a95 a_edge delta05 delta50 delta95 delta_edge',summaries)
    save('predictive','model period bin observed sim05 sim50 sim95 fraction_le fraction_ge',checks)

if __name__=='__main__':
    reproduce()
    x,b=bins(F)
    recovery(x,counts(Y,b),np.random.default_rng(2007))
    predict(x,b,np.random.default_rng(2008))
