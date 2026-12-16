"""Leave one frequency bin's outcomes out. Use conditional holdout only as sensitivity."""
from zero_test import *
from study import Y,D
from scipy.special import gammaln
def predict(grouped,j,late,period=False):
    # Fit using all six bins except for withheld observations. Keep fixed
    # Old English risk sets. Integrate the Poisson-binomial distribution.
    f=CENTRE[B] if grouped else F
    train=B!=j
    target=(B==j)&((Y[1]==1) if late else True)
    lr=np.log(f/.001)
    # collapse duplicate frequencies in target via repeated Bernoulli updates
    hz=np.exp(br.B[:,None,None]*lr+br.A[None,:,None])
    prior=-.5*((br.B[:,None]/.6)**2+((br.A+1.5)/1.5)**2)
    deltas=br.DELTA if period else [0.]
    probs=[]
    logweights=[]
    from scipy.special import logsumexp
    for delta in deltas:
        early=.25*np.exp(-delta/2)
        last=.75*np.exp(delta/2)
        lp=prior-.5*delta**2
        for tt,dur,eligible in [(1,early,train|late),(2,last,train)]:
            live=eligible&(Y[tt]==1)
            lost=eligible&(Y[tt-1]==1)&(Y[tt]==0)
            lp=lp-dur*hz[:,:,live].sum(2)+np.log(-np.expm1(-dur*hz[:,:,lost])).sum(2)
        logweights.append(logsumexp(lp))
        p=softmax(lp)
        pmf=np.ones((*p.shape,1))
        for h in hz[:,:,target].transpose(2,0,1):
            q=np.exp(-h*(last if late else early+last))[:,:,None]
            tmp=np.zeros((*p.shape,pmf.shape[-1]+1))
            tmp[:,:,:-1]=pmf*(1-q)
            tmp[:,:,1:]+=pmf*q
            pmf=tmp
        probs.append((p[:,:,None]*pmf).sum((0,1)))
    mix=softmax(np.array(logweights))@np.array(probs)
    np.testing.assert_allclose(mix.sum(),1)
    return mix

def run():
    rows=[]
    for j in range(6):
        for grouped in (True,False):
            for late,period in ([(False,False),(True,False),(False,True)] if j==0 else [(False,False)]):
                pmf=predict(grouped,j,late,period)
                obs=int(OBS[2,j])
                lo,hi=np.searchsorted(pmf.cumsum(),[.05,.95])
                rows.append(dict(bin=6-j,model='centres' if grouped else 'exact',holdout='late' if late else 'both',
                                 period=period,risk=len(pmf)-1,observed=obs,imputed_mid=int(D['assumed_middle'][B==j].sum()),
                                 mean=pmf@np.arange(len(pmf)),q05=lo,q95=hi,p_zero=pmf[0],p_one=pmf[1],
                                 p_observed=pmf[obs],log_score=np.log(pmf[obs]),p_le=pmf[:obs+1].sum()))
    save('holdout',rows)
if __name__=='__main__':run()
