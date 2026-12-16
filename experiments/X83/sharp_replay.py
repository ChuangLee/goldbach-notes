"""Self-contained finite checks of SHARP.md. Python 3.9, NumPy 2."""
import json
import math
import numpy as np


def kl(x,y):
    x=np.asarray(x,float)
    y=np.asarray(y,float)
    assert np.all(x>=0.) and np.all(y>=0.)
    assert abs(x.sum()-1.)<1.e-10 and abs(y.sum()-1.)<1.e-10
    ok=x>0.
    assert np.all(y[ok]>0.)
    return float(x[ok]@np.log(x[ok]/y[ok]))


def ber(x):
    return np.array([(1+x)/2,(1-x)/2])


def postmag(A,t,coef,frac):
    # Uniform binary prior at level -1. frac is the fraction of all row
    # labels identifying the hidden bit. It contributes frac*J(r)/t.
    if t<=frac:
        return 1.
    if (frac+A*A)/t+coef*A*A/(t*t)<=1.:
        return 0.
    def gap(r):
        return ((1.-frac/t)*math.atanh(r)
                - A*math.atanh(A*r)/t-coef*A*A*r/(t*t))
    a,b=0.,math.nextafter(1.,0.)
    assert gap(b)>0.
    for _ in range(65):
        mid=(a+b)/2
        if gap(mid)<0.:
            a=mid
        else:
            b=mid
    ans=(a+b)/2
    assert abs(gap(ans))<1.e-7
    return ans


def channel(rows, A, g1, g2, gother):
    frac=1./rows
    last=int(round(math.log2(rows)))
    assert (1<<last)==rows
    # One row with two genuine winners, the rest have a strict fixed winner.
    # Symmetric binary hidden state is the sign of a centered Gaussian.
    gains=np.full((rows,2),gother)
    gains[0]=[g1,-g2]
    bias=np.zeros((rows,2))
    bias[:,1]=-2.
    bias[0,1]=-A/2.
    vals=np.array([np.max(bias+gains*A*h,axis=1) for h in (1,-1)])
    winners=np.array([np.argmax(bias+gains*A*h,axis=1) for h in (1,-1)])
    assert np.all(winners[0]==0) and winners[1,0]==1 and np.all(winners[1,1:]==0)
    assert np.linalg.norm(vals[0]-vals[1])>0
    V=np.stack([gains.flatten(),-gains.flatten()],axis=1)
    def q(r):
        T=np.zeros((rows,2))
        T[:,0]=1.
        T[0]=ber(r)
        return T.flatten()/rows
    def p(r):
        return ber(A*r)
    def coef(r):
        return q(r)@(gains.flatten()**2)
    # First informative channel is exactly one level before t=frac.
    # Thus the only asymmetric conditional source is at full disclosure.
    path=[(1.,0.)]
    stages=[]
    pred=used=info=cap=0.
    largest_mismatch=0.
    transfers=[]
    contractions=[]
    sdpi_tests=0
    min_slack=1.
    leaves_seen=0
    for n in range(last+1):
        t=2.**-n
        children=[]
        stage_cost=np.zeros(6)
        for prob,b in path:
            a=coef(b)
            r=postmag(A,t,a,frac)
            if n<last-1:
                assert r==0.
            if n==last-1:
                assert 0.<r<1.
            if n==last:
                assert r==1.
            assert abs(b)<=r+1.e-12
            endpoint=[0.] if r==0 else [r,-r]
            w=np.array([1.] if r==0 else [(1+b/r)/2,(1-b/r)/2])
            assert abs(w@np.array(endpoint)-b)<1.e-11
            # Check the posterior optimum by the Gibbs formula, including zero masses.
            for H in [-1.,1.]:
                def distance(b1):
                    if H*b1==-1.:
                        return math.inf
                    return ((kl(p(H),p(b1))+kl(q(H),q(b1)))/t+
                            np.dot(q(b),(V@(p(H)-p(b1)))**2)/(2*t*t))
                bayes=np.array([v*(1+H*e)/(1+H*b) for e,v in zip(endpoint,w)])
                bare=np.array([v*math.exp(-distance(e)) for e,v in zip(endpoint,w)])
                assert np.allclose(bayes,bare/bare.sum(),rtol=1.e-8,atol=1.e-10)
            if r!=1.:
                # Pointwise variational upper bound tested at barycenters of arbitrary
                # candidate binary posteriors. The analytic optimum is used in the proof.
                for z in np.linspace(-.997,.997,71):
                    def distance_at(H,u):
                        return ((kl(p(H),p(u))+kl(q(H),q(u)))/t+
                                np.dot(q(b),(V@(p(H)-p(u)))**2)/(2*t*t))
                    tmp=0.
                    for H,pH in zip((1.,-1.),ber(b)):
                        norm=sum(v*math.exp(-distance_at(H,e)) for e,v in zip(endpoint,w))
                        tmp+=pH*math.exp(-distance_at(H,z))/norm
                    assert tmp<=1.+1.e-9
                    leaves_seen+=1
            # Inequality (C) tested directly on the current posterior face.
            for e in endpoint:
                for c in ([e] if abs(e)==1. else np.linspace(-1.,1.,129)):
                    slack=(t*kl(ber(c),ber(e))-kl(p(c),p(e))-kl(q(c),q(e))
                           -a*A*A*(c-e)**2/(2*t))
                    min_slack=min(min_slack,slack)
                    assert slack>=-1.e-10
                    sdpi_tests+=1
            pp=np.array([p(e) for e in endpoint])
            qq=np.array([q(e) for e in endpoint])
            assert np.max(abs(w@pp-p(b)))<1.e-10 and np.max(abs(w@qq-q(b)))<1.e-10
            Ea=np.zeros(6)
            for e,v in zip(endpoint,w):
                children.append((prob*v,e))
                dp=kl(p(e),p(b))
                dq=kl(q(e),q(b))
                dI=kl(ber(e),ber(b))
                W2=(V@(p(e)-p(b)))**2/(2*t)
                Ea+=v*np.array([q(b)@W2,q(e)@W2,dp,dq,t*dI,dp+dq+q(b)@W2])
            assert Ea[4]<=Ea[5]+1.e-9
            stage_cost+=prob*Ea
            largest_mismatch=max(largest_mismatch,abs(Ea[0]-Ea[1]))
            if n>=1:
                # E[V delta delta^T V^T] in the all-label quadratic bound
                # from the preceding posterior. Before the last round the previous
                # source was always symmetric. Coordinate Gram is rank one.
                ss=(V@(pp-p(b)).T)
                R=(np.sqrt(q(0.))[:,None]*ss)
                sig=float(np.linalg.eigvalsh((R*w)@R.T).max())
                assert sig<=(2*t)**2+1.e-9
                assert (w@(ss.T**2)).max()<=2*t+1.e-9
            if len(w)==2 and n>=1:
                for H in (np.eye(2),
                          np.array([[.12,.20,.25,.43],[.56,.15,.17,.12]]),
                          np.array([[.9,.1],[.1,.9]])):
                    ns=w@H
                    mi=sum(v*kl(col,ns) for v,col in zip(w,H))
                    dkl=q0=q1=0.
                    for j,Pj in enumerate(ns):
                        prior=w*H[:,j]/Pj
                        newq=prior@qq
                        dkl+=Pj*kl(newq,q(b))
                        # This sign rule maximizes (posterior-2prior) dot J
                        # over every indicator vector J.
                        J=(newq>2*q(b))
                        q0+=Pj*(q(b)@J)
                        q1+=Pj*(newq@J)
                    assert dkl<=2*t*mi+1.e-10
                    assert q1<=2*q0+2*t*mi/(math.log(2)-.5)+1.e-10
                    transfers.append((dkl,2*t*mi,q1,q0))
                    if mi>1.e-9:
                        contractions.append(dkl/(2*t*mi))
        path=children
        pred+=stage_cost[0]
        used+=stage_cost[1]
        info+=stage_cost[4]
        cap+=stage_cost[5]
        stages.append(dict(n=n,r=r,pre=stage_cost[0],post=stage_cost[1],
                           KL_p=stage_cost[2],KL_q=stage_cost[3]))
    assert info<=cap+1.e-10 and largest_mismatch>1.e-6
    return dict(rows=rows,A=A,gains=[g1,-g2,gother],stages=stages,
                posterior_grid=leaves_seen,auxiliary_tests=len(transfers),
                convex_grid=sdpi_tests,convex_min_slack=min_slack,
                max_transfer_ratio=max(contractions),max_conditional_gap=largest_mismatch,
                pred=pred,post=used,info=info,cap=cap)


def conditional_asymmetry():
    # Rademacher endpoints with ties resolved toward H=-1. Dyadic fractions
    # make both equalities exact, including on mixed-sign inputs.
    A=.25
    gains=np.array([[1.,-.5],[.5,.5]])
    bias=np.array([[0.,-A/2],[0.,-2.]])
    values=np.array([np.max(bias+gains*A*h,axis=1) for h in (1.,-1.)])
    winners=np.array([np.argmax(bias+gains*A*h,axis=1) for h in (1.,-1.)])
    assert np.array_equal(winners,np.array([[0,0],[1,0]]))
    signs=np.array([[1.,1.],[1.,-1.],[-1.,1.],[-1.,-1.]])
    differences=signs@(values[0]-values[1])
    assert np.array_equal(differences,np.array([.5,0.,0.,-.5]))
    H=2*(differences>0).astype(float)-1.
    b=float(H.mean())
    assert b==-.5
    q=lambda r: np.r_[ber(r),1.,0.]/2
    p=lambda r: ber(A*r)
    V=np.array([gains.flatten(),-gains.flatten()]).T
    qprev=q(b)
    # Psi strictly convex for t=1 since (1-c) > A^2 + a*A^2,
    # strictly concave for t=1/2. The first layer does nothing.
    a=qprev@(gains.flatten()**2)
    assert .5>A*A*(1+a)
    assert postmag(A,.5,a,.5)==1.
    pre=post=KL=0.
    for h in H:
        W2=(V@(p(h)-p(b)))**2
        pre+=qprev@W2/4
        post+=q(h)@W2/4
        KL+=kl(q(h),qprev)/4
    exact=-b*(1-b*b)*A*A*(1.-.5**2)/2
    assert abs(post-pre-exact)<1.e-12 and post>pre>0
    return dict(A=A,prior=b,pre=pre,post=post,ratio=post/pre,KLq=KL)


def omitted_entropy():
    # No action KL term. Query the next exact Gibbs message.
    t=1./32.
    A=1.5/64.
    # Genuine max-affine table. Bias ensures distinct Gaussian values
    # while leaving the p-only KKT quadratic coefficient equal to one.
    gain=np.array([1.,-1.])
    bias=np.array([0.,-A/2])
    actions=np.array([bias+h*gain*A for h in (1.,-1.)])
    assert np.array_equal(np.argmax(actions,axis=1),np.array([0,1]))
    assert np.array_equal(np.max(actions,axis=1),np.array([A,A/2]))
    assert postmag(A,t,1.,0.)==0.
    r=postmag(A,t/2.,1.,0.)
    left=kl(ber(r),ber(0.))
    right=t*math.log(2.)
    assert left>right
    return dict(t=t,A=A,posterior=r,Dq=left,tI=right,ratio=left/right)


def artificial(seed,n,groupweight,trigger,draws=600):
    # One real spectrum and a fixed conditional branch. It is not asserted
    # to be generated by the posterior optimum. Counts are multinomial,
    # including cases with more than 10^12 draws in an individual group.
    rng=np.random.default_rng(seed)
    R=32768.
    eta=.0001
    tau=2.**-n
    g=math.sqrt(tau*R)
    tm=math.exp(eta*R)
    ngrp=len(groupweight)
    assert abs(sum(groupweight)-1.)<1.e-9 and ngrp>=3
    q=np.repeat(np.array(groupweight)/4.,4)
    qprime=np.repeat(np.array([.64,.34]+[.02/(ngrp-2)]*(ngrp-2))/4.,4)
    assert np.max(qprime/q)<tm
    p=np.array([1.e-10,.42,2.e-10,.00002,.12,0.])
    p[-1]=1.-p.sum()
    pp=p.copy()
    pp[0]+=trigger*g
    pp[1]+=.14*g
    pp[2]+=.38*g
    pp[3]+=.015*g
    pp[4]+=.002*g
    pp[-1]=1.-pp[:-1].sum()
    D=kl(pp,p)
    assert D<eta*R/8
    delta=np.where(pp>tm*p,pp-p,0.)
    alpha=float(delta.sum())
    assert alpha>g/12 and alpha<=2*D/(eta*R)
    b=pp-p-delta
    assert np.dot(b*b,1./p)<=2*tm*D
    assert kl(delta/alpha,p)<=2*D/alpha+math.log(1./alpha)
    # Right singular directions are disjoint. Left coefficient vectors are
    # q-orthogonal by the four signs in each group.
    h=np.array([1.,0.]+[.27]*(ngrp-2))
    m=np.array([1.e-12,1.e-12]+[1.]*(ngrp-2))
    coeff=np.array([[x*h[l],y*m[l],x*y*1.e-12] for l in range(ngrp)
                    for x,y in ((1,1),(1,-1),(-1,1),(-1,-1))])
    blocks=np.array([[1.,1.,0.,0.,0.,0.],[0.,0.,1.,1.,0.,0.],[0.,0.,0.,0.,1.,0.]])
    V=coeff@blocks
    assert abs(V).max()<=1.
    right=blocks*np.sqrt(p)
    pblock=(right**2).sum(axis=1)
    right=right/np.sqrt(pblock)[:,None]
    M=np.sqrt(q[:,None]*p)*V
    lam=((coeff**2).T@q)*pblock
    assert np.max(abs((right@M.T)@M-lam[:,None]*right))<1.e-10
    assert lam[0]>tau*tm**8 and tau/tm**5<=lam[1]<=tau*tm**8 and lam[2]<tau/tm**5
    vh=np.outer(coeff[:,0],blocks[0])
    vm=np.outer(coeff[:,1],blocks[1])
    vl=np.outer(coeff[:,2],blocks[2])
    sigma=(vm*vm)@p
    good=sigma<=tm**(-16)
    assert good.sum()==8
    assert abs(q@sigma-lam[1])<1.e-15
    assert np.all(np.max(vm*vm,axis=1)*tau<=tm**5*sigma)
    W=V@(pp-p)/math.sqrt(tau)
    low=vl@b/math.sqrt(tau)
    middle=vm@(pp-p)/math.sqrt(tau)
    raw=V@delta/math.sqrt(tau)
    midsp=vm@delta/math.sqrt(tau)
    high=vh@b/math.sqrt(tau)
    assert np.max(abs(W-low-middle-raw+midsp-high))<1.e-9
    assert tm*(q@(low*low))<=2*D/tm**3
    assert np.max(abs(middle[good]))<math.sqrt(R)/12
    # Raw observation with a dummy symbol.
    A=2.**math.ceil(math.log2(alpha))
    ref=np.r_[p/2,.5]
    rawdist=np.r_[delta/A,1-alpha/A]
    hraw=math.ceil(2048*A*A*math.log(math.e/A)/(tau*R))
    draws_raw=rng.multinomial(hraw,rawdist,size=draws)
    rawhat=(draws_raw[:,:-1]@V.T)*(A/(hraw*math.sqrt(tau)))
    raw_kl=kl(rawdist,ref)
    assert raw_kl<=math.log(2.)+kl(delta/alpha,p)
    raw_cost=tau*R*hraw*raw_kl
    assert raw_cost<=100000*(alpha*D*math.log(math.e/alpha)+alpha**2*math.log(math.e/alpha)**2)
    # Independent middle observation with p included as baseline.
    midlaw=np.r_[(p+delta)/2,(1-alpha)/2]
    mid_kl=kl(midlaw,ref)
    assert mid_kl<=D
    hm=math.ceil(1./(tm*tau))
    counts=rng.multinomial(hm,midlaw,size=(3,draws))
    one=(2*(counts[:,:,:-1]@vm.T)/hm-vm@p)/math.sqrt(tau)
    med=np.median(one,axis=0)
    # Conditional mean and variance before taking a median.
    second=(vm**2)@midlaw[:-1]
    first=vm@midlaw[:-1]
    assert np.max(abs((2*first-vm@p)/math.sqrt(tau)-midsp))<1.e-8
    assert np.all(4*(second-first**2)/(hm*tau)<=2*tm*(vm**2)@(p+pp)+1.e-12)
    # Independent high-frequency Gaussian observations.
    z=(b/np.sqrt(p))@right[0]
    noise=tau*rng.normal(size=draws)/math.sqrt(lam[0])
    highhat=np.outer((z+noise)/math.sqrt(tau),coeff[:,0]*math.sqrt(pblock[0]))
    highvar=tau*coeff[:,0]**2*pblock[0]/lam[0]
    assert abs(q@highvar/tau-1.)<1.e-10
    s2=tau*tau/lam[0]
    ref2=tau*tm**8
    gaussian_kl=.5*(s2/ref2-1+math.log(ref2/s2)+z*z/ref2)
    assert gaussian_kl<=math.log(lam[0]/tau)+D/(tau*tm**7)
    pred=rawhat-med+highhat
    J=(np.abs(pred)>=math.sqrt(R)/2)&good[None,:]
    target=(np.abs(W)>=math.sqrt(R))&good
    assert np.any(target) and np.any((np.abs(W)<math.sqrt(R)/12.)&good)
    omitted=int(np.sum((~J)&target[None,:]))
    false=int(np.sum(J&(np.abs(W)[None,:]<math.sqrt(R)/12)))
    assert omitted==0 and false==0
    return dict(seed=seed,n=n,R=R,groups=ngrp,draws=draws,good=int(good.sum()),
                log2_spectrum=np.log2(lam).tolist(),W_over_threshold=(W/math.sqrt(R)).tolist(),
                alpha=alpha,Dp=D,Dq=kl(qprime,q),raw_samples=hraw,middle_samples=hm,
                raw_cost=raw_cost,middle_cost=3*hm*tau*R*mid_kl,
                high_cost=tau*R*gaussian_kl,raw_peak_error=float(abs(rawhat-raw).max()/math.sqrt(R)),
                G_peak_error=float(abs(highhat-high).max()/math.sqrt(R)),
                index_hits=float(qprime@target),omitted=omitted,false=false)


def prices():
    # Dimension-free arithmetic for the absorbing sums. Includes branches
    # with tiny alpha. No Gibbs assumption in this calculation.
    eta=.0001
    attempts=0
    active=0
    largest=[0.]*5
    for n in (13,20,44,101,251,501,901):
        t=2.**-n
        for power in (-390,-115,-12,-2,0,4,19,55):
            D=2.**power
            prices=np.zeros(5)
            for k in range(15,n+3):
                R=2.**k
                attempts+=1
                if D>eta*R/8.:
                    prices[0]+=R
                    prices[1]+=(n+1)*t*R
                    continue
                alpha=min(.25,2*D/(eta*R))
                prices[2]+=R*alpha*alpha
                if alpha>math.sqrt(t*R)/12.:
                    active+=1
                    prices[1]+=(n+1)*t*R
                    prices[3]+=alpha*D*math.log(math.e/alpha)+alpha**2*math.log(math.e/alpha)**2
                prices[4]+=(math.exp(-eta*R)+t)*R*D
            rel=prices/D
            assert rel.max()<1.e8
            largest=[max(x,float(y)) for x,y in zip(largest,rel)]
    return dict(cases=attempts,active=active,max_ratios=largest)


def rounded(x):
    if isinstance(x,dict):
        return {k:rounded(v) for k,v in x.items()}
    if isinstance(x,list):
        return [rounded(v) for v in x]
    if isinstance(x,(float,np.floating)):
        return round(float(x),8) or 0.
    if isinstance(x,np.integer):
        return int(x)
    return x


if __name__=="__main__":
    result=dict(channel=[channel(8,.36,1.,.4,.125),channel(16,.22,.8,.5,.3)],
                missing_q=omitted_entropy(),
                asymmetry=conditional_asymmetry(),
                spectra=[artificial(8301,46,[.20,.27,.53],1.15),
                         artificial(8317,49,[.19,.38,.31,.12],1.08)],
                dyadic_cost=prices())
    print(json.dumps(rounded(result),sort_keys=True,allow_nan=False,indent=2))
