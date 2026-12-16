"""Finite checks for SQUARE.md. Python 3.9+, NumPy 2.0.2 or later."""
import itertools
import json
import math
import numpy as np


def fmt(x):
    return float("%.9g" % float(x))


def kl(p, q):
    mask = p>0
    assert np.all(q[mask]>0)
    return float((p[mask]*np.log(p[mask]/q[mask])).sum())


def up(x):
    return 0. if x==0 else 2.**math.ceil(math.log2(x))


def bands(seed, leaf_prior, nu, base, high, kmax, n=12):
    """Two possible terminal leaves, so every conditional posterior is explicit."""
    rng = np.random.default_rng(seed)
    pi = np.array([1-leaf_prior,leaf_prior])
    nu = np.array(nu,dtype=float)
    nu /= nu.sum()
    F = np.stack((base,high))
    F = np.stack((F,1-F),axis=-1)
    p = np.tensordot(pi,F,axes=1)
    w = (p+.5)/2
    mu = nu[:,None]*w
    assert abs(mu.sum()-1)<1e-14
    # Real singular projection in weighted coordinates.
    V = rng.normal(size=(3,4,F.shape[1]*2))
    V /= np.max(np.abs(V),axis=-1)[:,:,None]
    V = V.reshape(3,4,F.shape[1],2)
    ts = np.sqrt(mu.ravel())
    H = V.reshape(12,-1)*ts[None,:]
    right=np.linalg.svd(V.reshape(12,-1)*np.sqrt(np.repeat(nu,2))[None,:],
                        full_matrices=False)[2]
    Q=np.linalg.qr(right[1:4].T*np.sqrt(w.ravel())[:,None],mode="reduced")[0]
    R=((H@Q)@Q.T)/ts[None,:]
    sigma=(R**2)@mu.ravel()
    assert sigma.max()<=1+1e-13
    total_r=np.zeros(12)
    total_info = 0.
    entropy_drop= -np.sum(mu*0.)
    def entropy(A):
        return -float((nu[:,None]*A*np.log(A)).sum())
    entropy_drop=entropy(p)-sum(pi[l]*entropy(F[l]) for l in range(2))
    records=[]
    for l in range(2):
        pp=F[l]
        U = nu[:,None]*pp
        D=kl(U,nu[:,None]*p)
        total_info+=pi[l]*D
        ratio=pp/p
        Rweight=np.zeros(12)
        weight=0.
        delta_sum=np.zeros_like(pp)
        pieces=[]
        k=1
        while k<=kmax:
            mask=(ratio>2)&(np.log2(ratio)>=k)
            if k<kmax:
                mask&=np.log2(ratio)<2*k
            z=pp*mask
            eps=float((z*nu[:,None]).sum())
            delta=z-eps*w
            delta_sum+=delta
            q=max(1/k**2,up(eps))
            rho=(z+(q-eps)*w)*nu[:,None]/q
            assert rho.min()>=-1e-14 and abs(rho.sum()-1)<1e-12
            assert np.allclose(q*(rho-mu),nu[:,None]*delta)
            assert np.max(z/w)<=2.**(3*k)
            d=kl(rho,mu)
            assert d<=6*k*eps/q +1e-12
            weight+=k*eps
            mode="small" if eps<=1/k**2 else "large"
            if mode=="small":
                r=q*(R**2)@rho.ravel()
                assert np.all(r<=2.**(4*k)*sigma+1e-11)
                Rweight+=r
            if eps:
                pieces.append([k,mode,fmt(eps),fmt(q),fmt(d)])
            k*=2
        total_r+=pi[l]*Rweight
        assert weight<=6*D+1e-11
        small=pp-p-delta_sum
        t2=float(np.sum(nu[:,None]*small**2/w))
        assert t2<=60*D+1e-10
        kappa=up(max(2.**(-n),weight))
        cost=0.
        for k,mode,eps,q,d in pieces:
            N=max(k,math.ceil(2**n*q/kappa))
            assert math.sqrt(q/N)<=math.sqrt(kappa/2**n)+1e-12
            cost+=N*d
        assert cost<=100*2**n
        records.append({"leaf":l, "KL":fmt(D),"sum_k_eps":fmt(weight),
                        "t2":fmt(t2),"kappa":fmt(kappa),
                        "band_k_mode_eps_q_KL":pieces,"joint_KL_by_2n":fmt(cost/(2**n))})
    assert np.max(total_r/sigma)<=4.01
    assert abs(total_info-entropy_drop)<1e-12
    return {"input_seed_n_kmax":[seed,n,kmax],"terminal_entropy_drop":fmt(entropy_drop),
            "max_conditional_r_over_sigma":fmt(np.max(total_r/sigma)),
            "records":records}


def median_clip(k,N,a,prob,W0,W1,mode):
    """All 2**N possible paths of a two-point source, including extreme outliers."""
    q=1/k**2
    c=math.sqrt(k*q)
    tau=math.sqrt(q/N)
    assert N>=k
    bits=np.array(list(itertools.product((0,1),repeat=N)),dtype=np.int8)
    count=bits.sum(1)
    weights=prob**count*(1-prob)**(N-count)
    assert abs(weights.sum()-1)<1e-12
    R=bits.astype(float)*a
    W=bits*(W1-W0)+W0
    target=q*((1-prob)*W0+prob*W1)
    d=target-q*prob*a
    r=q*a*a*prob
    raw=q*R.mean(1)+d
    sampleW=q*W.mean(1)
    if mode=="tiny":
        assert r<=c**2
        lo=np.full(len(bits),-np.inf)
        hi=-lo
        for j in reversed(range(1,N+1)):
            length=N//j
            means=q*R[:,:j*length].reshape(-1,j,length).mean(2)
            M=np.median(means,1)
            left=np.maximum(lo,M-8*c*tau*math.sqrt(j))
            right=np.minimum(hi,M+8*c*tau*math.sqrt(j))
            # If a tail intersection becomes empty at j, do not include any
            # still smaller index. Maintain the last nonempty intersection.
            if j==N:
                active=np.ones(len(bits),dtype=bool)
            active&=left<=right
            lo=np.where(active,left,lo)
            hi=np.where(active,right,hi)
        value=np.clip(np.clip(raw-d,lo,hi)+d,-4*q,4*q)
    else:
        value=np.clip(raw,sampleW-6*c*tau,sampleW+6*c*tau)
    err=(value-target)/tau
    M=float(weights@np.expm1(err**2/(256*c**2)))
    bias=float(weights@err)
    second=float(weights@(err**2))
    b2=min(r,c*c)
    assert M<=12*b2/(c*c)+1e-12
    assert abs(bias)<=20*b2/c+1e-12
    assert second<=90*b2+1e-12
    raw_max=float(np.max(np.abs(raw-target)/tau))
    assert np.all(np.abs(value)<=max(4*q, q+6*c*tau)+1e-12)
    return {"mode":mode,"k_N_outlier_p":[k,N,a,prob],"r":fmt(r),
            "raw_max":fmt(raw_max),"final_max":fmt(np.abs(err).max()),
            "bias":fmt(bias),"second":fmt(second),"exp_moment_minus_one":fmt(M)}


def cross(seed,s,m,x,y):
    """Finite realization of the exact conditional-information comparison (S3)."""
    rng=np.random.default_rng(seed)
    pi=rng.dirichlet(np.full(x,.7))
    Q=rng.dirichlet(np.full(y,.3),size=x)
    marg=pi@Q
    joint=pi[:,None]*Q
    post=joint/marg[None,:]
    W=rng.uniform(-1,1,size=(s,m,y))
    true=np.einsum("xy,iuy->xiu",Q,W)
    winners=np.argmax(true,axis=-1)
    X=W.transpose(2,0,1)[None,:,:,:]-true[:,None,:,:]
    assert np.max(np.abs(np.einsum("xy,xyiu->xiu",Q,X)))<1e-12
    current=[]
    bias_total=0.
    for i in range(s):
        one=np.eye(m)[winners[:,i]]
        nominal=pi@one
        cond=post.T@one
        P=joint[:,:,None]*cond[None,:,:]
        Q0=joint[:,:,None]*nominal[None,None,:]
        assert abs(P.sum()-1)<1e-12
        I=kl(P,Q0)
        I2=sum(marg[j]*kl(cond[j],nominal) for j in range(y))
        assert abs(I-I2)<1e-11
        loss=.3*X[:,:,i,:]**2
        lhs=float(np.sum(P*loss))
        bound=I+math.log(float(np.sum(Q0*np.exp(loss))))
        assert lhs<=bound+1e-12
        current.append([fmt(I),fmt(lhs),fmt(bound)])
        bias_total+=np.sum(P*loss)-np.sum(Q0*loss)
    return {"seed":seed,"info_lhs_rhs":current,"effect_of_omitting_dependence":fmt(bias_total)}


def paid_masks():
    # If a tiny support is identified and then sampled without mixing in a
    # reference component, the KL per unit mass is unbounded.
    seq=[]
    k=1
    for j in [5,10,20,40,80]:
        mu=2.**(-j)
        eps=3*mu
        # z is mass 3*mu on a single atom of reference probability mu.
        norm_cost=eps*math.log(1/mu)
        t=eps+(1-eps)*mu
        cost=t*math.log(t/mu)+(1-t)*math.log1p(-eps)
        assert 0<=cost<=6*k*eps
        seq.append([j,fmt(norm_cost/eps),fmt(cost/eps)])
    assert seq[-1][1]>40 and seq[-1][2]<1
    return seq


if __name__=="__main__":
    print(json.dumps({
        "original":bands(733901,2**-14,[5,7,9,1,2],
            [.34,.13,.02,.001,.00001],[.94,.81,.93,.99,.85],8),
        "transfer":bands(738166,.0007,[1,2,3,4,5,6,7,1],
            [.4,.27,.08,.014,.006,.0005,.0002,.00001],
            [.99,.94,.99,.76,.75,.75,.6,.95],8),
        "estimators":[median_clip(*x) for x in [
            (2,10,1.e4,1.e-12,-1,1,"tiny"),
            (4,12,9.e5,2.e-14,.3,-.85,"tiny"),
            (2,10,14,.03,1,-1,"normal"),
            (4,11,55,.06,-.4,.9,"normal"),
        ]],
        "missing_baseline_j_KL_plain_KL_padded":paid_masks(),
        "posterior_original":cross(73317,4,3,9,5),
        "posterior_transfer":cross(73005,5,4,18,11),
    },sort_keys=True,indent=2))
