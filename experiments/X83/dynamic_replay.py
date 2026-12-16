"""Checks the moving-spectrum estimate and the conditional channel. NumPy >= 2."""
import math
import json
import numpy as np


def D(p,q):
    assert np.all(q[p>0]>0)
    return float((p[p>0]*np.log(p[p>0]/q[p>0])).sum())


def spec(M,t):
    lam=np.linalg.svd(M,compute_uv=False)**2
    phi=lambda c: float(np.sum(c*lam/(c+lam)))
    cost=float(np.sum(np.minimum(t,lam*lam/t)))
    assert cost<=6*(phi(t)-phi(t/2))+1.e-9
    return phi(t),phi(t/2),cost


def tree(seed, B,m,s,y,N,zero):
    rng=np.random.default_rng(seed)
    F=rng.exponential(size=(N,y,B))
    F=F/F.sum(axis=-1,keepdims=True)
    if zero:
        F=np.eye(B)[F.argmax(axis=-1)]
    nu=rng.uniform(.1,1,size=y)
    nu/=nu.sum()
    F=(F*nu[None,:,None]).reshape(N,-1)
    V=rng.uniform(-1,1,(s*m,y*B))
    c=rng.uniform(-.1,.1,(s,m))
    U=((F@V.T).reshape(N,s,m)+c).argmax(axis=2)
    Q=np.eye(m)[U].reshape(N,-1)/s
    cost=mis=entropy=0.
    drift_checks=0
    worst=-1.
    for n in range((N-1).bit_length()+1):
        t=2.**(-n)
        r=N//(1<<n)
        for a in range(0,N,r):
            p=F[a:a+r].mean(axis=0)
            q=Q[a:a+r].mean(axis=0)
            M=np.sqrt(q[:,None]*p[None,:])*V
            A,_,W=spec(M,t)
            cost+=r*W/N
            if n==0:
                mis+=W
            if r>=2:
                drift=0.
                for b in (a,a+r//2):
                    pn=F[b:b+r//2].mean(axis=0)
                    qn=Q[b:b+r//2].mean(axis=0)
                    Mn=np.sqrt(qn[:,None]*pn[None,:])*V
                    Mmis=np.sqrt(q[:,None]*pn[None,:])*V
                    fee=D(pn,p)+D(qn,q)
                    entropy+=fee*r/(2*N)
                    h=((np.sqrt(pn)-np.sqrt(p))**2).sum()+((np.sqrt(qn)-np.sqrt(q))**2).sum()
                    assert h<=fee+1.e-9
                    drift+=(spec(Mn,t)[0]-A-4*h)/2
                    Wn=spec(Mn,t/2)[2]
                    Wmis=spec(Mmis,t/2)[2]
                    assert Wmis<=2*Wn+8*np.sum((Mn-Mmis)**2)+1.e-9
                    mis+=r*Wmis/(2*N)
                drift_checks+=1
                worst=max(worst,drift)
                assert drift<=1.e-9
    assert cost<=6*(1+4*entropy)+1.e-9
    assert mis<=2*cost+8*entropy+1.e-9
    assert entropy<=math.log(B*m)+1.e-8
    return dict(seed=seed,shape=[B,m,s,y,N],pure=zero,drift_checks=drift_checks,
                worst_drift=worst,KL=entropy,synchronous=cost,lagged=mis)


def binary(A,n_max,gain=1.):
    # +/- input with anti-symmetric row actions. Q_actual is a Bernoulli
    # label distribution, and V^T Q_actual V is independent of that law.
    from math import atanh, log
    V=gain*np.array([[1.,-1.],[-1.,1.]])
    tprev=1.
    prev=0.
    sums=np.zeros(8)
    for n in range(n_max+1):
        t=2.**(-n)
        if A*A*(1/t+gain*gain/(t*t))<=1.:
            r=0.
        else:
            def gap(r):
                return atanh(r)-A*atanh(A*r)/t-A*A*gain*gain*r/(t*t)
            lo=0.
            hi=math.nextafter(1.,0.)
            assert gap(hi)>0.
            for _ in range(64):
                mid=(hi+lo)/2
                if gap(mid)<0:
                    lo=mid
                else:
                    hi=mid
            r=(hi+lo)/2
            assert abs(gap(r))<1.e-5
        for old in [prev,-prev]:
            pair=[(0.,1.)] if r==0 else [(r,(1+old/r)/2),(-r,(1-old/r)/2)]
            p=(1+np.array([A,-A])*old)/2
            q=(1+np.array([1.,-1.])*old)/2
            # The old profile P is determined by C_{n-1}. G is constant.
            M=np.sqrt(q[:,None]*p[None,:])*V
            lam,E=np.linalg.eigh(M@M.T)
            low=E[:,lam<=tprev]
            proj=low@low.T
            K=V.T@np.diag(np.sqrt(q))@proj@np.diag(np.sqrt(q))@V
            assert np.max(np.abs(K))<=1.+1.e-9
            aa=((K*K)@p)/tprev
            assert aa.max()<=1.+1.e-9
            gross=np.zeros(2)
            for new,chance in pair:
                pn=(1+np.array([A,-A])*new)/2
                qn=(1+np.array([1.,-1.])*new)/2
                delta=pn-p
                resp=V@delta
                pre=q@(resp*resp)/tprev
                post=qn@(resp*resp)/tprev
                h=K@delta
                b=delta@h/tprev
                low_cap=D(pn,p)+p@(np.expm1(h/tprev)-h/tprev)
                assert b<=low_cap+1.e-9
                gross+=chance*np.exp(h/tprev)
                info=D(qn,q)
                T6_cap=D(pn,p)+q@(resp*resp)/(2*t)
                sums+=chance*np.array([pre,post,b,low_cap,D(pn,p),info,t*info,T6_cap])/2.
            assert np.max(np.log(gross)-aa)<1.e-9
        prev=r
        tprev=t
    assert sums[6]<=sums[7]+1.e-9
    return dict(A=A,gain=gain,n_max=n_max,charges=dict(zip(
        ["pre","post","low","low_cap","KLp","KLq","weighted_information","weighted_cap"],sums)))


def lost_condition():
    # Only scalar subgaussian controls are assumed in this synthetic negative test.
    # One of m labels gets a large response on one random date T.
    # At date T the label is revealed. T is uniform on n dates.
    cases=[]
    for m in (4,8,16,32):
        log_horizon=m*math.log(m)
        amp2=log_horizon
        old=amp2/m
        new=amp2
        entropy=math.log(m)
        # A genuine first-hit time with bounded conditional hazard:
        # use m^m uniform dates and stop after half, else no event.
        # Survival event implies probability <=2/m^m.
        # E W_{u}^2 is made tiny at each date while P(new action=u)=1 on the event.
        assert math.log(2./m)-log_horizon<=-amp2/2
        cases.append(dict(m=m,horizon=m**m,KL_upper=entropy,
                          predicted=old/2,activated=new/2,ratio=m))
    return cases


def rounded(x):
    if isinstance(x,dict):
        return {k:rounded(v) for k,v in x.items()}
    if isinstance(x,list):
        return [rounded(v) for v in x]
    if isinstance(x,(float,np.floating)):
        return round(float(x),8) or 0.
    return x


result=dict(martingale=[tree(801,3,6,4,5,128,True),tree(821,5,9,3,8,256,False)],
            joint_channel=[binary(.26,3),binary(.07,5),binary(.31,5,.15),binary(.24,6,.08)],
            after_revelation=lost_condition())
print(json.dumps(rounded(result),sort_keys=True,indent=2,allow_nan=False))
