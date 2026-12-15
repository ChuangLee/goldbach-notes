"""Independent finite moment and dynamic-order checks for DIMENSION.md. NumPy only."""
from functools import lru_cache
from itertools import combinations, product, permutations
from fractions import Fraction as F
import json, math
from collections import defaultdict
import numpy as np

SEED=2718281828
rng=np.random.default_rng(SEED)
TOL=2e-8
statistics=defaultdict(float)
checks=defaultdict(int)
def equal(name,a,b):
    checks[name]+=1
    r=float(np.abs(a-b).max(initial=0)) if np.ndim(a-b) else float(abs(a-b))
    statistics[name]=max(statistics[name],r)
    assert r<=TOL,(name,r)
def le(name,a,b):
    checks[name]+=1
    assert a<=b+TOL, (name,a,b)
    if b>TOL:
        statistics[name]=max(statistics[name],float(a/b))
def spectral(x,f):
    l,u=np.linalg.eigh(x)
    return (u*f(l)[...,None,:])@u.conj().swapaxes(-1,-2)
def root(x):
    return spectral(x,lambda e:np.sqrt(np.maximum(e,0)))
def sign(x):
    return spectral(x,lambda e:np.sign(e)*(np.abs(e)>2e-13))
def op(x):
    return abs(np.linalg.eigvalsh(x)).max()
def trnorm(x):
    return abs(np.linalg.eigvalsh(x)).sum()
def phi(x):
    return np.sqrt(np.maximum(np.linalg.eigvalsh(x),0)).sum(-1)
def positive(n,rank=None):
    if rank is None: rank=n
    v=rng.standard_normal((n,rank))+1j*rng.standard_normal((n,rank))
    a=v@v.conj().T
    return a/a.trace().real
def pure(v):
    v=np.asarray(v)
    return np.outer(v,v.conj())/np.vdot(v,v)
def product_marginal(r,m,n):
    z=r.reshape(m,n,m,n)
    return z.trace(axis1=1,axis2=3),z.trace(axis1=0,axis2=2)
def swap(r,m,n):
    return r.reshape(m,n,m,n).transpose(1,0,3,2).reshape(m*n,m*n)
def mixing(d):
    # A random subset of s amplitudes of modulus 1/sqrt(s), with independent 4th-root phases.
    # Symmetric exchangeability and sum |u_j|^2=1 reduce third moments to E[1/s], E[1/s^2].
    if d==1: return {1:F(1)}
    if d==2: return {1:F(1,3), 2:F(2,3)}
    first,second=F(2,d+1),F(6,(d+1)*(d+2))
    candidates=[]
    for sizes in combinations(range(1,d+1),3):
        xs=[F(1,s) for s in sizes]
        ps={}
        for i,s in enumerate(sizes):
            x,y,z=xs[i],xs[(i+1)%3],xs[(i+2)%3]
            p=(second-(y+z)*first+y*z)/((x-y)*(x-z))
            if p: ps[s]=p
        if min(ps.values())>=0:
            assert sum(ps.values())==1 and sum(v/s for s,v in ps.items())==first
            assert sum(v/(s*s) for s,v in ps.items())==second
            candidates.append((sum(math.comb(d,s)*4**(s-1) for s in ps),ps))
    return min(candidates,key=lambda p:p[0])[1]
@lru_cache(None)
def design(d):
    weights,points=[],[]
    for s,mass in mixing(d).items():
        for S in combinations(range(d),s):
            for phases in product([1,1j,-1,-1j],repeat=s-1):
                v=np.zeros(d,complex)
                v[list(S)]=(1,*phases)
                points.append(pure(v))
                weights.append(float(mass/math.comb(d,s)/4**(s-1)))
    P,p=np.array(points),np.array(weights)
    target=np.zeros([d]*6)
    for perm in permutations(range(3)):
        target+=np.eye(d**3).reshape([d]*6).transpose(0,1,2,*(x+3 for x in perm))
    moment=np.einsum('z,zij,zkl,zab->zikajlb',p,P,P,P,optimize=False).sum(0) if d<=3 else np.einsum('z,zij,zkl,zab->ikajlb',p,P,P,P,optimize=False)
    equal("design_moment",moment,target/(d*(d+1)*(d+2)))
    return P,p
def cond(e,m,n):
    P,p=design(m)
    raw=np.einsum('zji,iajb->zab',P,e.reshape(m,n,m,n),optimize=True)
    prob=raw.trace(axis1=1,axis2=2).real
    law=m*p*prob
    equal("probabilities",law.sum(),1)
    return law,raw/np.where(prob>1e-14,prob,1)[:,None,None]
def oriented(e,V,m,n,G_override=None):
    d=max(m,n)
    A,B=product_marginal(e,m,n)
    C=e-np.kron(A,B)
    G=root(B) if G_override is None else G_override
    P,p=design(m)
    prob,Bz=cond(e,m,n)
    equal("tower",np.einsum('z,zab->ab',prob,Bz),B)
    X=V-np.kron(np.eye(m),product_marginal(V,m,n)[1]/m)
    X4=X.reshape(m,n,m,n)
    x=np.einsum('zji,iajb->zab',P,X4,optimize=True)
    measured=(m+1)*np.einsum('z,zab,zba->',prob,x,Bz-B)
    score=np.trace(V@C).real
    equal('D2',measured,score)
    K=m*np.einsum('z,zij,zab->iajb',p,P,x@G@x,optimize=True).reshape(m*n,m*n)
    Y=X@np.kron(np.eye(m),G)@X
    T=product_marginal(Y,m,n)[1]
    L=np.einsum('sajb,bc,icsd->iajd',X4,G,X4,optimize=True).reshape(m*n,m*n)
    lifted=np.kron(np.eye(m),T)
    equal('D3',(lifted+Y+L)/((m+1)*(m+2)),K)
    le('D3_lower',0,-np.linalg.eigvalsh(-lifted-L).max())
    le('D3_upper',0,np.linalg.eigvalsh(lifted-L).min())
    R=np.trace(B@T).real
    V2=V@np.kron(np.eye(m),G)@V
    R0=np.trace(B@product_marginal(V2,m,n)[1]).real
    le('D4_centered',R,R0)
    raw=np.einsum('z,zab,zba->',prob,(x@G@x),Bz+B).real
    upper=(4*R+2*op(G)*op(X)**2)/((m+1)*(m+2))
    le('D4',raw,upper)
    if G_override is not None: return
    Z=root(Bz)-G
    inv=spectral(B,lambda a:1/np.sqrt(np.maximum(a,1e-16)))
    drop=phi(B)-prob@phi(Bz)
    equal('D5',np.einsum('z,ab,zba->',prob,inv,Z@Z),2*drop)
    le('D5_Cauchy',float(score**2)/(m+1)**2,4*drop*raw)
    le('D6',score**2,4*(4*R+2*op(X)**2)*drop)
    le('D7',R0,math.sqrt(d))
    le('D7_schur',op(V)**2,2.25*math.sqrt(d))
    le('D7_center',op(X)**2,9*math.sqrt(d))
    return float(drop)
def pair(e,m,n):
    A,B=product_marginal(e,m,n)
    C=e-np.kron(A,B)
    U=sign(C)
    mu,P=np.linalg.eigh(A)
    lam,Q=np.linalg.eigh(B)
    basis=np.kron(P,Q)
    ratios=np.outer(np.maximum(mu,0),1/np.maximum(lam,1e-14)).reshape(-1)
    mask=np.outer(ratios,ratios)>=1
    V=basis@((basis.conj().T@U@basis)*mask)@basis.conj().T
    W=U-V
    drop1=oriented(e,V,m,n)
    drop2=oriented(swap(e,m,n),swap(W,m,n),n,m)
    oriented(e,2*positive(m*n)-np.eye(m*n),m,n,G_override=positive(n))
    actual=trnorm(C)**2
    budget=math.sqrt(max(m,n))*(drop1+drop2)
    le('D8',actual,176*budget)
    return actual/max(budget,1e-12)
def partial(r,dims,keep):
    discard=[u for u in range(len(dims)) if u not in keep]
    perm=list(keep)+discard
    block=math.prod(dims[u] for u in keep)
    a=r.reshape(dims+dims).transpose(perm+[i+len(dims) for i in perm])
    return a.reshape(block,-1,block,math.prod(dims[u] for u in discard)).trace(axis1=1,axis2=3)
def dynamic(dims):
    # All permutations and every positive-probability trajectory. At each node test the two-direction ledger.
    n=len(dims)
    d=max(dims)
    base=positive(math.prod(dims),rank=2)
    w={(i,j):float(rng.uniform(.4,2)) for i,j in combinations(range(n),2)}
    wstar=[max(v for pair,v in w.items() if i in pair) for i in range(n)]
    trajectory=defaultdict(lambda:0)
    def visit(r,labels,history,prefix):
        local=[dims[i] for i in labels]
        one={i:partial(r,local,[k]) for k,i in enumerate(labels)}
        cost=0
        drop=0
        for i,j in combinations(labels,2):
            e=partial(r,local,[labels.index(i),labels.index(j)])
            correlation=trnorm(e-np.kron(one[i],one[j]))**2
            cost+=2*w[i,j]*correlation
            for a,b in ((i,j),(j,i)):
                ee=e if a==i else swap(e,dims[i],dims[j])
                prob,post=cond(ee,dims[a],dims[b])
                drop+=wstar[b]*(phi(one[b])-prob@phi(post))
        le("D9_node",cost,352*math.sqrt(d)*drop)
        trajectory["charged"]+=prefix*cost/len(labels)
        trajectory["drop"]+=prefix*drop/len(labels)
        if len(labels)==1:
            history={**history,labels[0]:r}
            trajectory["mass"]+=prefix
            trajectory["paths"]+=1
            for i,j in combinations(range(n),2):
                trajectory[i,j]+=prefix*np.kron(history[i],history[j])
            return
        for j in labels:
            rest=tuple(i for i in labels if i!=j)
            perm=[labels.index(i) for i in (j,*rest)]
            rr=partial(r,local,perm)
            prob,post=cond(rr,dims[j],r.shape[0]//dims[j])
            for p,child in zip(prob,post):
                if p>1e-13:
                    visit(child,rest,{**history,j:one[j]},prefix*p/len(labels))
    visit(base,tuple(range(n)),{},1)
    equal("D9_mass",trajectory["mass"],1)
    final=0
    for i,j in combinations(range(n),2):
        true=partial(base,dims,[i,j])
        approx=trajectory[i,j]
        for x,y in zip(product_marginal(true,dims[i],dims[j]),product_marginal(approx,dims[i],dims[j])):
            equal("single_exact",x,y)
        final+=w[i,j]*trnorm(true-approx)**2
    limit=sum(wstar[i]*(phi(partial(base,dims,[i]))-1) for i in range(n))
    le("D9_Jensen",final,trajectory["charged"])
    le("D9_sum",trajectory["charged"],352*math.sqrt(d)*trajectory["drop"])
    le("D9_telescoping",trajectory["drop"],limit)
    le("D1",final,352*math.sqrt(d)*limit)
    return {"dims":dims,"paths":trajectory["paths"],"weighted_error":float(final),
            "charged":float(trajectory["charged"]),"potential_drop":float(trajectory["drop"]),
            "total_potential":float(limit)}
def cases():
    original={}
    extra={}
    for m,n in ((2,2),(2,3),(3,3),(3,4),(4,5),(2,6)):
        worst=0
        for rank in (1,2,m*n):
            eta=positive(m*n,rank)
            eta=.99999*eta+1e-5*np.eye(m*n)/(m*n)
            worst=max(worst,pair(eta,m,n))
        original[str((m,n))]=worst
    for d in (2,3,5):
        flip=swap_rows=np.eye(d*d).reshape(d,d,d,d).transpose(1,0,2,3).reshape(d*d,d*d)
        for sgn in (-1,1):
            eta=(np.eye(d*d)+sgn*flip)/(d*(d+sgn))
            extra[str(("Werner",d,sgn))]=pair(eta,d,d)
    for d in (2,3,4):
        # Centered coherence between a heavy level in one marginal and light levels on the other.
        eta=np.zeros((d*d,d*d))
        for i in range(1,d):
            v=np.zeros(d*d)
            v[i]=v[d*i]=1
            eta+=pure(v)/(d-1)
        extra[str(("heavy_light",d))]=pair(eta,d,d)
    return original,extra
def removal():
    # Discarding the reverse term fails. U has balanced signs on d levels, B is a classical bit.
    # Phi(B)-E Phi(B_z) <= sqrt(2) E u_z^2 = sqrt(2)/(d+1), TV trace norm=1.
    no_reverse={}
    for d in (2,4,16,256,65536):
        no_reverse[str(d)]=float((d+1)/math.sqrt(2*d))
    # The tetrahedral qubit POVM has the second moment, but lacks the third moment.
    X,Y,Z=(np.array(x) for x in ([[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]))
    points=np.array([(np.eye(2)+(a*X+b*Y+c*Z)/math.sqrt(3))/2 for a,b,c in product([-1,1],repeat=3) if a*b*c==1])
    signs=np.array([[np.trace(p@v).real for v in (X,Y,Z)] for p in points])
    equal("tetra_second",signs.T@signs/4,np.eye(3)/3)
    third=np.prod(signs,axis=1).mean()
    assert abs(third)>.18
    return {"without_reverse_ratio_lower":no_reverse,"2design_three_axis_moment":float(third)}
u,v=cases()
record={"seed":SEED,"original_D8_ratio_without_constant":u,"transfer":v,"removed":removal(),
        "dynamic":[dynamic((2,2,2)),dynamic((2,3,2)),dynamic((2,2,2,2))],
        "designs":{d:{"outcomes":len(design(d)[0]),"mix":{k:str(v) for k,v in mixing(d).items()}} for d in range(2,7)},
        "checks":dict(checks),"max_equal_error_or_le_ratio":dict(statistics)}
print(json.dumps(record,indent=2,sort_keys=True))
