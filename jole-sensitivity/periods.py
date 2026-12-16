"""Full-cohort sensitivity using a mean-one gamma hazard multiplier, integrated analytically.
Fixed variances are assumptions, not estimates. Computes the period fits from scratch.
"""
from independent import *
from simulation import simulate
def period(mid,var=0,hold=False):
    a,v,p=grid(1)
    ds=np.linspace(-4,4,81)
    logs=[];probs=[]
    use=(b>0) if hold else np.ones(len(obs),bool)
    lr=np.log(freq*1000)
    H=np.exp(a[:,:,None]+v[:,:,None]*lr)
    def logS(h):return -np.log1p(var*h)/var if var else -h
    for d in ds:
        e=np.exp(-d/2)*(mid-800)/1200
        tot=e+np.exp(d/2)*(2000-mid)/1200
        s1=logS(H[:,:,use&(obs==1)]*e)
        s2=logS(H[:,:,use&(obs==1)]*tot)
        lp=p-d*d/2+(s1+np.log(-np.expm1(s2-s1))).sum(2)
        lp+=logS(H[:,:,use&(obs==2)]*tot).sum(2)
        lp+=np.log(-np.expm1(logS(H[:,:,use&(obs==0)]*e))).sum(2)
        logs.append(lp)
        if hold:
            q=np.exp(logS(H[:,:,~use]*tot))
            single=sum(q[:,:,i]*np.prod(1-np.delete(q,i,axis=2),axis=2) for i in range(12))
            probs.append((single*softmax(lp,axis=None)).sum())
    W=softmax(np.array(logs),axis=None)
    wd=W.sum((1,2))
    print('period',mid,'variance',var,'holdout',hold,'beta',quant(v,W.sum((0,2))),'ratio',np.exp(quant(ds,wd)),'P1',wd@probs if hold else '-',flush=True)
def const(var):
    a,v,p=grid()
    for f,y in zip(freq,obs):
        h=np.exp(a+v*np.log(1000*f))
        z=-np.log1p(h*var)/var
        x=-np.log1p(h*.25*var)/var
        p+=z if y==2 else np.log(-np.expm1(-0.0+x)) if y==0 else x+np.log(-np.expm1(z-x))
    print('constant',var,summary(p),flush=True)
def projection(var):
    # Population optimum of the fitted no-frailty period model under this generator.
    h=np.exp(-1.5)*(freq*1000)**(-.5)
    S=lambda z:(1+var*z)**(-1/var) if var else np.exp(-z)
    m=S(.25*h);n=S(h)
    def risk(z):
        alpha,beta,delta=z
        u=np.exp(alpha)*(freq*1000)**beta
        e=.25*u*np.exp(-delta/2);l=.75*u*np.exp(delta/2)
        return (m*e+n*l-(1-m)*np.log(-np.expm1(-e))-(m-n)*np.log(-np.expm1(-l))).sum()
    r=minimize(risk,[-1.5,-.5,0.],method='BFGS')
    assert abs(r.jac).max()<1e-4
    print('population projection no real time effect',var,r.x,'ratio',np.exp(r.x[2]),flush=True)
for var in [0,.5,1]:
    projection(var)
    if var:const(var)
    period(1100,var)
period(1200)
period(1100,hold=True)
