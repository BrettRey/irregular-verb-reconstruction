"""From project root: python3 frequency-shape/check.py"""
import csv,sys
from pathlib import Path
import numpy as np
from scipy.special import logsumexp,softmax,ndtri
from scipy.stats import qmc,chi2
from scipy.optimize import minimize
from scipy.interpolate import CubicSpline
out=Path(__file__).resolve().parent
sys.path.insert(0,str(Path.cwd()))
from study import F,D,Y
verbs=D['verb']
early,late=Y[1]==0,(Y[1]==1)&(Y[2]==0)
span=np.where(early,.25,np.where(late,.75,0))
exposure=np.where(early,0,np.where(late,.25,1))
freq={'CELEX':F}
for w in ['0','0.5']:
    with open('results/bnc_counts.csv') as file:
        m={r['verb']:float(r['rate']) for r in csv.DictReader(file) if r['mixed_weight']==w}
    freq['BNC'+w]=np.array([m[v] for v in verbs])
# Specify the spline through its second derivative at interior knots.
# Zero curvature at the boundaries. Anchor value and slope at log ratio zero.
knots=np.arange(-8,6.1,3.5)
curv=CubicSpline(knots,np.eye(5)[:,1:-1],bc_type='natural')
# Invert the tridiagonal linear map from interior values to knot curvatures.
basis=CubicSpline(knots, np.eye(5)[:,1:-1]@np.linalg.inv(curv(knots,2)[1:-1]),bc_type='natural')
assert np.allclose(basis(knots,2),np.eye(5)[:,1:-1])
scale=np.sqrt(2*(len(knots)-2)/(3*(len(knots)-1)))
def design(x,model,sd,d=0):
    z=np.stack([np.ones_like(x),x],1)
    if d:z[:]=[0,d==1]
    if model=='linear':return z
    if model=='quadratic':return np.c_[z,sd*[x*x/2,x,np.ones_like(x)][d]]
    h=basis(x,d)
    if d==0:h-=basis(0)+x[:,None]*basis(0,1)
    if d==1:h-=basis(0,1)
    return np.c_[z,h*sd/scale]
def ll(eta,sel):
    h=np.exp(np.clip(eta,-300,80))
    a=span[sel];t=np.where(a>0,a,1)*h
    return -exposure[sel]*h+np.where(a>0,np.log(-np.expm1(-t)),0)
def fit(X,sel,power,seed):
    p=X.shape[1];A=X[sel]
    mu=np.zeros(p);mu[0]=-1.5
    prec=np.r_[1/1.5**2,1/.6**2,np.ones(p-2)]
    def obj(b,hess=False):
        eta=A@b;h=np.exp(np.clip(eta,-300,80))
        t=np.minimum(span[sel]*h,500)
        g=t/np.expm1(np.where(t==0,1,t))
        if hess:return A.T@((exposure[sel]*h+g*(t+g-1))[:,None]*A)+np.diag(prec)
        return (.5*((b-mu)**2@prec)-ll(eta,sel).sum(),prec*(b-mu)+A.T@(exposure[sel]*h-g))
    b=minimize(obj,mu,jac=True,hess=lambda b:obj(b,True),method='trust-exact',tol=1e-7).x
    assert max(abs(obj(b)[1]))<.0001
    L=np.linalg.cholesky(np.linalg.inv(obj(b,True)))
    u=qmc.Sobol(p+1,scramble=True,seed=seed).random_base2(power)
    df=7
    z=ndtri(u[:,:p])/np.sqrt(chi2.ppf(u[:,p:],df)/df)
    draws=b+z@L.T
    logw=-.5*((draws-mu)**2@prec)+.5*(df+p)*np.log1p((z*z).sum(1)/df)
    for k in range(0,len(z),2048):
        sl=slice(k,k+2048)
        logw[sl]+=ll(draws[sl]@A.T,sel).sum(1)
    w=softmax(logw)
    return draws,w,1/(w@w)/len(w)
def save(name,rows):
    with open(out/(name+'.csv'),'w') as f:
        c=csv.DictWriter(f,fieldnames=list(rows[0]));c.writeheader();c.writerows(rows)
def summary(v,w):
    i=np.argsort(v)
    return dict(mean=w@v,lo=v[i[np.searchsorted(w[i].cumsum(),.05)]],hi=v[i[np.searchsorted(w[i].cumsum(),.95)]],positive=w@(v>0))
def run():
    scores=[];derivs=[];preds=[]
    folds=np.array([np.random.default_rng(seed).permutation(len(F))%10 for seed in (177,901,2401)])
    for src,f in freq.items():
        x=np.log(f/.001);assert x.min()>knots[0] and x.max()<knots[-1]
        for model in ['linear','quadratic','spline']:
            for sd in ([0] if model=='linear' else [.08,.04,.16]):
                X=design(x,model,sd)
                meta=dict(series=src,model=model,sd=sd)
                ess=[];logpred=np.empty((2,len(folds),len(F)))
                for rep,fold in enumerate(folds):
                    for k in range(10):
                        test=fold==k
                        for r in range(2):
                            B,w,e=fit(X,~test,11,10000*r+rep*100+k)
                            ess.append(e)
                            logpred[r,rep,test]=np.log(w@np.exp(ll(B@X[test].T,test)))
                logp=np.logaddexp(*logpred)-np.log(2)
                if model=='linear':ref=logp
                delta=logp-ref;pair=delta.mean(0)
                for i,v in enumerate(verbs):
                    preds.append(dict(**meta,verb=v,**{f'fold{j}':folds[j,i] for j in range(3)},**{f'logp{j}':logp[j,i] for j in range(3)}))
                scores.append(dict(**meta,elpd=logp.sum(1).mean(),gain=pair.sum(),paired_se=np.std(pair,ddof=1)*np.sqrt(len(F)),min_gain=delta.sum(1).min(),max_gain=delta.sum(1).max(),scramble_gap=abs(np.diff(logpred.sum(2),axis=0)).max(),min_ess_fraction=min(ess)))
                print(src,model,sd,np.round(list(scores[-1].values())[3:],3),flush=True)
                B,w,e=fit(X,np.ones(len(f),bool),15,1771)
                for d in [1,2]:
                    for val in [5,10,30,100,300,1000,3000,10000]:
                        z=design(np.log(np.array([val])/1000),model,sd,d)[0]
                        derivs.append(dict(**meta,order=d,per_million=val,**summary(B@z,w)))
                z=design(np.log(np.array([1000,10])/1000),model,sd,1)
                derivs.append(dict(**meta,order='slope difference',per_million='1000 minus 10',**summary(B@(z[0]-z[1]),w)))
        save('scores',scores);save('derivatives',derivs);save('heldout',preds)
if __name__=='__main__':run()
