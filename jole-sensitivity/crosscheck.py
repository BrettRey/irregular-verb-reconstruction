"""Check the constant-rate mixed fits with Gauss–Legendre integration, direct
survival differences and integer gamma shapes. Construct a detection counterexample."""
from independent import *
from scipy.special import roots_legendre
from simulation import mle
def integrate(order,var):
    xa,wa=roots_legendre(order)
    xb,wb=roots_legendre(order)
    a=(3.5*xa-1.5)[:,None]
    v=(1.1*xb-.5)[None,:]
    logw=np.log(np.outer(wa,wb))-.5*(((a+1.5)/1.5)**2+(v/.6)**2)
    for f,y in zip(freq,obs):
        h=np.exp(a)*(1000*f)**v
        def survival(t):
            if var==0:return np.exp(-t*h)
            if var==.5:return (2/(2+t*h))**2
            return 1/(1+t*h)
        q=[1-survival(.25), survival(.25)-survival(1),survival(1)][y]
        with np.errstate(divide='ignore'):logw+=np.log(np.maximum(q,0))
    p=softmax(logw,axis=None)
    return (v*p).sum()
for var in [0,.5,1]:
    lo,hi=[integrate(k,var) for k in (120,210)]
    print(var,lo,hi,4**-hi)
    assert abs(lo-hi)<1e-6
# All verbs share the same drop in irregular share (two points on one logistic
# curve). At either date counts have Poisson mean exposure * f * share.
# A modern positive observation backfills the middle under the continuity rule.
for N in (100000,1000000,10000000):
    mid=1-np.exp(-N*freq*(.2+.01))
    end=1-np.exp(-N*freq*.01)
    def project(z):
        h=np.exp(z[0]+z[1]*np.log(freq*1000))
        return np.sum(mid*h*.25+end*h*.75-(1-mid)*np.log(-np.expm1(-h*.25))-(mid-end)*np.log(-np.expm1(-h*.75)))
    result=minimize(project,[-1.5,-.5],method='BFGS')
    assert abs(result.jac).max()<1e-4
    print('exposure, expected middle and modern counts, apparent beta',N,mid.sum(),end.sum(),result.x[1])
