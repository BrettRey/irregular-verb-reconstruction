"""Recreate paired histories from seed protocol, independently fit slopes and grouped likelihood.
Also run fixed-mean gamma mixing sensitivities with paired inverse-survival draws.
The 14 original scenarios are compared with stored results only AFTER fitting.
"""
from independent import *
from scipy.optimize import least_squares
def simulate(f,theta,variance=0):
    beta,alpha,delta=theta
    seed=[42117,round(-beta*1000),round(-alpha*1000),round((delta+2)*100),1100]
    block=300 if delta else 1000
    h=np.exp(alpha+beta*np.log(f*1000))
    u=h*.25*np.exp(-delta/2)
    whole=u+h*.75*np.exp(delta/2)
    def S(z):return np.exp(-z) if variance==0 else (1+variance*z)**(-1/variance)
    ys=[]
    for i in range(0,5000,block):
        rng=np.random.default_rng(seed+([i] if i else []))
        dice=rng.uniform(size=(2,min(block,5000-i),len(f)))
        first=dice[0]<S(u)
        end=first&(dice[1]<(S(whole)/S(u)))
        ys.append(np.concatenate([first,end],axis=1))
    e,l=np.hsplit(np.vstack(ys),2)
    return e,l

def mle(old,mid,end,x,drop=False):
    # Vectorized Newton solution of survivor and failure score equations
    X=np.c_[np.ones(len(x)),np.log(x*1000)]
    th=np.tile([-1.5,-.5],(len(mid),1))
    for _ in range(22):
        h=np.exp(th@X.T)
        grad=0; info=0
        for t,r,k in [(.25,old,mid),(.75,mid,end)]:
            z=t*h
            # score of a failure is z/(exp(z)-1)
            g=z/np.expm1(np.minimum(z,700))
            score=(r-k)*g-z*k
            neg2=(r-k)*g*(z+g-1)+z*k
            if drop and t==.75:
                score[end[:,0]==0,0]=0
                neg2[end[:,0]==0,0]=0
            grad=grad+score@X
            info=info+np.einsum('nk,ki,kj->nij',neg2,X,X)
        step=np.linalg.solve(info,grad[:,:,None])[:,:,0]
        th+=step/np.maximum(1,np.max(abs(step@X.T),axis=1))[:,None]
        if abs(step).max()<1e-10:break
    assert abs(step).max()<1e-8
    return th[:,1]

def evaluate(design,theta,variance=0):
    f=freq if design=='exact' else cent[b]
    m,n=simulate(f,theta,variance)
    J=(b[:,None]==np.arange(4)).astype(int)
    o=J.sum(0)
    mid=m@J; end=n@J
    # dates centred at 1300 have offsets -500,-200,+700
    with np.errstate(divide='ignore',invalid='ignore'):
        rates=np.where(end>0,(500*np.log(o)+200*np.log(mid)-700*np.log(end))/780000,np.log(o/mid)/300)
        slope=(np.log(rates)@np.array([-3,-1,1,3]))/(10*np.log(cent[1]/cent[0]))
        slope[((mid==0)|(end==o)|((end==0)&(mid==o))).any(1)]=np.nan
    est={'published':slope,'grouped':mle(o,mid,end,cent[:4]),'discard_zero':mle(o,mid,end,cent[:4],True)}
    return est,mid,end,m,n

def gains(a,b,beta):
    good=np.isfinite(a+b)
    e=(a[good]-beta)**2;g=(b[good]-beta)**2
    ra,rb=np.sqrt([e.mean(),g.mean()])
    return len(e),ra-rb,(e/(2*ra)-g/(2*rb)).std(ddof=1)/np.sqrt(len(e))
if __name__=='__main__':
    settings=[(-.5,-1.5,0),(-.35,-1.5,0),(-.65,-1.5,0),(-.5,-1.5,-.6),(-.5,-1.5,.6),(-.5,-1.,0),(-.5,-2.,0)]
    print('design case paired n / regression RMSE minus grouped / SE; paired n / discard minus grouped / SE; largest discrepancy')
    for design in ['exact','center']:
        for i,theta in enumerate(settings):
            fits,mid,end,m,n=evaluate(design,theta)
            with np.load(ROOT/f'results/zero_{design}_{i}.npz') as data:
                assert np.array_equal(data['middle'],mid[:,0]) and np.array_equal(data['modern'],end[:,0])
                diffs=[]
                for k in fits:
                    np.testing.assert_array_equal(np.isfinite(fits[k]),np.isfinite(data[k]))
                    diffs.append(np.nanmax(abs(fits[k]-data[k])))
                print(design,i,*gains(fits['published'],fits['grouped'],theta[0]),*gains(fits['discard_zero'],fits['grouped'],theta[0]),max(diffs),flush=True)
                if i==0:
                    print('baseline coverages from stored intervals',[(k,((data[k+'_lo']<=-.5+1e-10)&(data[k+'_hi']>=-.5-1e-10)).mean().item()) for k in ['exact','group']])
                    for count in [0,1]:
                        j=end[:,0]==count
                        print('stratum',count,*gains(fits['published'][j],fits['grouped'][j],theta[0]))
        for var in [0,.5,1]:
            fits,mid,end,m,n=evaluate(design,settings[0],var)
            fits['individualMLE']=mle(1,m.astype(int),n.astype(int),freq)
            ok=np.isfinite(fits['published'])
            print('gamma',design,var,'n',sum(ok),'paired',gains(fits['published'],fits['grouped'],-.5))
            for k,arr in fits.items():
                err=arr[ok]+.5
                print(k,'bias,RMSE',err.mean(),np.sqrt((err**2).mean()))
