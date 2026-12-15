"""Enumerate adaptive measurements. Tests of local identities, no eigensolver for product optima."""
from itertools import chain, combinations, product
from math import comb, prod
from functools import reduce
import json
import numpy as np

EPS = 3e-9
def kprod(xs):
    return reduce(np.kron, xs, np.ones((1,1), complex))
def pure(v):
    a=np.array(v,complex)
    return np.outer(a, a.conj())/np.vdot(a,a)
def sub(a, dims, keep):
    """Ordered partial trace, no preexisting global states are used in measurement."""
    drop=[i for i in range(len(dims)) if i not in keep]
    order=list(keep)+drop
    s=prod(dims[i] for i in keep)
    t=a.shape[0]//s
    A=a.reshape(dims+dims).transpose(order+[i+len(dims) for i in order])
    return A.reshape(s,t,s,t).trace(axis1=1,axis2=3)
def ss(seq,k=1):
    return list(chain.from_iterable(combinations(seq,t) for t in range(k,len(seq)+1)))
def hs(a):
    return np.vdot(a,a).real
def trnorm(a):
    return abs(np.linalg.eigvalsh(a)).sum()
def entropy(a):
    ev=np.linalg.eigvalsh(a)
    assert ev.min()>=-EPS and abs(ev.sum()-1)<EPS
    ev=ev[ev>1e-13]
    return -ev@np.log(ev)
def near(a,b):
    assert np.max(np.abs(a-b))<EPS, (a,b)
def le(a,b):
    assert a<=b+EPS,(a,b)
def post(rho,tau):
    """Phase branch quotient by global phase, use one flat character per orbit."""
    d=len(tau)
    vals,U=np.linalg.eigh(tau)
    rest=len(rho)//d
    T=rho.reshape(d,rest,d,rest)
    for phase in (False, True):
        if phase:
            root=np.exp(2j*np.pi/3)
            vectors=(U@np.array([1]+[root**a for a in z]) for z in product(range(3),repeat=d-1))
            coeff=(2/3)/3**(d-1)
        else:
            vectors=U.T
            coeff=1/3
        for v in vectors:
            R=np.einsum("a,aibj,b->ij",v.conj(),T,v)
            p=np.trace(R).real
            if phase:
                near(p,1)
            if p<1e-13:
                continue
            yield coeff*p, R/p, phase, pure(v)
def check(name, rho, dims):
    n=len(dims)
    sets=ss(range(n))
    truth={S:sub(rho,dims,S) for S in sets}
    sig=np.zeros_like(rho)
    late=np.zeros_like(rho)
    rhs={S:np.zeros_like(a) for S,a in truth.items()}
    spent={S:0.0 for S in sets}
    jump=spent.copy()
    final=spent.copy()
    entropy_paid=0.
    total=0.
    def visit(eta, past, wrong, w):
        nonlocal sig,late,entropy_paid,total
        i=len(past)
        active=tuple(range(i,n))
        after=active[1:]
        td=dims[i:]
        tau=sub(eta,td,[0])
        entropy_paid+=w*entropy(tau)
        for S in (s for s in sets if s[0]==i):
            final[S]+=w*hs(sub(eta,td,[j-i for j in S]))
        if i==n-1:
            sig+=w*kprod(past+[tau])
            late+=w*kprod(wrong+[tau])
            total+=w
            return
        children=list(post(eta,tau))
        near(sum(z[0] for z in children),1.)
        for J in ss(after):
            J0=[j-i for j in J]
            B=sub(eta,td,J0)
            C=sub(eta,td,[0]+J0)-np.kron(tau,B)
            diag=0.
            inc=0.
            info=entropy(B)
            recovered=np.zeros_like(C)
            avg=np.zeros_like(B)
            for p,x,phase,l in children:
                y=sub(x,td[1:],[j-1 for j in J0])
                avg+=p*y
                info-=p*entropy(y)
                inc+=p*hs(y-B)
                if not phase:
                    diag+=p*hs(y-B)
                recovered+=p*(1.5*len(tau) if phase else 3.)*np.kron(l,y-B)
            near(recovered,C)
            near(avg,B)
            le(hs(C),1.5*inc)
            le(trnorm(C)**2,(6+3*len(tau)**2)*info)
            spent[J]+=w*hs(C)
            jump[J]+=w*inc
            for P in ss(range(i),0):
                rhs[P+(i,)+J]+=w*np.kron(kprod([past[j] for j in P]),C)
        for p,x,phase,l in children:
            visit(x,past+[tau],wrong+[l],w*p)
    visit(rho,[],[],1.)
    near(total,1)
    le(entropy(rho),entropy_paid)
    le(entropy_paid,entropy(sig))
    residual={}
    for S in sets:
        near(jump[S],final[S]-hs(truth[S]))
        le(spent[S],1.5*(1-hs(truth[S])))
        residual[S]=truth[S]-sub(sig,dims,S)
        near(residual[S],rhs[S])
    families=0
    for k in range(2,n+1):
        layer=list(combinations(range(n),k))
        for F in ss(layer):
            shadow={S[:i]+S[i+1:] for S in F for i in range(k)}
            le(sum(hs(residual[S]) for S in F),1.5*(k-1)**2*len(shadow))
            families+=1
        le(sum(hs(residual[S]) for S in layer),1.5*(k-1)**2*comb(n-1,k-1))
    # Incorrect surrogate: keep the post-measurement projector for measured sites.
    if name=='product':
        near(sig,rho)
        assert trnorm(late-rho)>.05
    if name=='bell-i':
        near(hs(residual[(0,1)]),.75)
        near(hs(late-sig),1/12)
    return dict(name=name,dims=dims,groups=families,
                root_purity=round(float(hs(rho)),8),
                entropy=round(float(entropy(rho))+0.,8),
                max_identity_residual_below=EPS)
def mixed(d,seed):
    g=np.random.default_rng(seed)
    a=g.standard_normal((d,d))+1j*g.standard_normal((d,d))
    z=a@a.conj().T
    return z/np.trace(z).real
def tests():
    yh=np.array([[0,-1j],[1j,0.]])
    Z=np.diag([1.,-1.])
    target=np.kron(yh,Z)/8
    tau=np.eye(2)/2
    joint=np.eye(4)/4+target
    # Restrict the phase design to real signs, killing the imaginary off-diagonal.
    for v in ([1,0],[0,1],[1,1],[1,-1]):
        near(np.einsum('a,aibj,b->ij',v,target.reshape(2,2,2,2),v),np.zeros((2,2)))
    j=sum(p*hs(x-tau) for p,x,_,_ in post(joint,tau))
    near(1.5*j,hs(target))
    return dict(real_sign_increment=0,complex_increment=round(float(j),10),correlation_hs_squared=float(hs(target)))
if __name__=='__main__':
    data=[('bell-i',pure([1,0,0,1j]),(2,2)),
          ('ghz',pure([1]+[0]*14+[1]),(2,)*4),
          ('w',pure([0,1,1j,0,-1,0,0,0]),(2,)*3),
          ('product',kprod([np.diag([.8,.2]),pure([1,2j]),mixed(2,5)]),(2,)*3),
          ('qubit_mix',mixed(16,100),(2,)*4),
          ('transfer',mixed(18,93),(3,2,3))]
    print(json.dumps(dict(trials=[check(*a) for a in data],sharp=tests()),indent=2,sort_keys=True))
