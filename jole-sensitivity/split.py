"""Independent period slopes. Same shared alpha and log-rate contrast priors.
The two log-frequency slopes get independent zero-centred normals of stated SD.
At a given pair of intercepts their likelihoods factor, allowing exact summation.
"""
from independent import *
def slopes(mid,sd=.6,scale=1):
    A=np.linspace(-5,2,140*scale+1)
    V=np.linspace(-2.4,1.6,200*scale+1)
    delta=np.linspace(-4,4,80*scale+1)
    intercept=np.linspace(-7,4,220*scale+1)
    logprior=-.5*((A[:,None]+1.5)/1.5)**2-.5*delta**2
    def block(eligible,live,t,sign):
        lp=np.zeros((len(intercept),len(V)))-.5*(V/sd)**2
        for f,s in zip(freq[eligible],live[eligible]):
            z=t*np.exp(intercept[:,None]+V*np.log(f*1000))
            lp+=-z if s else np.log(-np.expm1(-z))
        j=np.rint((A[:,None]+sign*delta/2+7)*20*scale).astype(int)
        np.testing.assert_allclose(intercept[j],A[:,None]+sign*delta/2,atol=1e-12)
        return lp[j]
    E=block(obs>=0,obs>=1,(mid-800)/1200,-1)
    L=block(obs>=1,obs==2,(2000-mid)/1200,1)
    W=softmax(logprior+logsumexp(E,axis=2)+logsumexp(L,axis=2),axis=None)
    Q=(softmax(E,axis=2)*W[:,:,None]).reshape(-1,len(V)).T@softmax(L,axis=2).reshape(-1,len(V))
    assert abs(Q.sum()-1)<1e-10
    j=np.arange(len(V))
    dif=j[None,:]-j[:,None]+len(V)-1
    mass=np.bincount(dif.ravel(),weights=Q.ravel())
    print('boundary, sd, grid',mid,sd,scale,'early',quant(V,Q.sum(1)),'late',quant(V,Q.sum(0)),'late-early',quant((np.arange(len(mass))-len(V)+1)*.02/scale,mass),'P(late slope more negative)',np.tril(Q,-1).sum()+.5*Q.trace(),'edge',Q[[0,-1],:].sum()+Q[:,[0,-1]].sum())
for mid in [1100,1200]:
    for sd in [.3,.6,1.2]:slopes(mid,sd)
slopes(1100,.6,2)
labels={r['verb']:r['class_set'] for r in read('historical/cohort_labels.csv')}
for j in [6,5]:
    k=counts(b,obs)[6-j]
    print('class',j,k,'rates',np.log(k[:-1]/k[1:])/[300,900])
strong=np.array([labels[n]=='s' for n in names])
for keep in [strong,~strong]:
    print('strong only' if keep[0] else 'all other labels',sum(keep),np.bincount(obs[keep]),fit(freq[keep],obs[keep]))
print('Top two frequency groups',[(str(w),labels[w]) for w in names[b>=4]])
