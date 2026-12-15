"""HIGHER H3-H7 adversarial tests. Run python3 -B, NumPy 2.x."""
import contextlib
import io
import json
import math
from collections import defaultdict
from itertools import combinations
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    import dimension_replay as core
SEED=577215664
core.rng=np.random.default_rng(SEED)
rng=core.rng
tol=1e-7
eqmax=defaultdict(float)
lemax=defaultdict(float)
counts=defaultdict(int)
def eq(key,u,v):
    err=float(np.max(np.abs(u-v)))
    eqmax[key]=max(err,eqmax[key])
    counts[key]+=1
    assert err<=tol, (key,err)
def le(key,u,v):
    assert u<=v+tol, (key,u,v)
    counts[key]+=1
    if v>tol:
        lemax[key]=max(lemax[key],float(u/v))
def tr(x):
    return np.trace(x,axis1=-2,axis2=-1)
def tr1(x,d):
    """Partial trace over the first d-dimensional factor, including batches."""
    t=x.shape[-1]//d
    return x.reshape(x.shape[:-2]+(d,t,d,t)).trace(axis1=-4,axis2=-2)
def tr2(x,m,n,k):
    return x.reshape(m,n,k,m,n,k).trace(axis1=1,axis2=4).reshape(m*k,m*k)
def trlast(x,u,v):
    return x.reshape(u,v,u,v).trace(axis1=1,axis2=3)
def swap(x,m,n,k):
    return x.reshape(m,n,k,m,n,k).transpose(1,0,2,4,3,5).reshape(m*n*k,m*n*k)
def sym(x):
    return (x+x.conj().swapaxes(-1,-2))/2
def anti(a,b):
    return a@b+b@a
def sylvester(t,y):
    z,u=np.linalg.eigh(sym(t))
    denom=z[...,None,:]+z[...,:,None]
    work=u.conj().swapaxes(-1,-2)@y@u
    coeff=np.divide(work,denom,out=np.zeros_like(work),where=denom>1e-12)
    return sym(u@coeff@u.conj().swapaxes(-1,-2))
def dual(y,n,a):
    R=tr1(y,n)
    z=a*np.kron(np.eye(n),R)
    h=sylvester(y+z,2*y)
    value=tr(y@(np.eye(y.shape[-1])-h)).real
    return z,h,value
def eigmin(x):
    return float(np.linalg.eigvalsh(sym(x)).min())
def op(x):
    return float(np.abs(np.linalg.eigvalsh(sym(x))).max())
def norm(x):
    return float(np.linalg.svd(x,compute_uv=False)[0])
def partial2(x,m,n,k):
    y=x@x
    return op(tr1(y,m)),op(tr2(y,m,n,k)),op(tr1(y,m*n))
def compressed_score(x,P,m):
    t=x.shape[-1]//m
    return np.einsum('zji,iajb->zab',P,x.reshape(m,t,m,t),optimize=True)
def layer(e,V,m,n,k,a,r,l,p1,p2):
    eye=np.eye(n*k)
    Y=tr1(e,m)
    eta_i=trlast(e,m,n*k)
    C=e-np.kron(eta_i,Y)
    Cr=tr2(C,m,n,k)
    z,H,g=dual(Y,n,a)
    h,U=np.linalg.eigh(H)
    ph=(h>.5+1e-11).astype(float)
    p=(U*ph)@U.conj().T
    P=np.kron(np.eye(m),p)
    L=eye-H
    eq("H4_sylvester",anti(Y+z,H),2*Y)
    le("H4_partial",a*op(tr1(H,n)),1)
    le("H4_projection",a*op(tr1(p,n)),2)
    le("H4_positive",0,eigmin(H))
    le("H4_unit",op(H),1)
    major=sylvester(z,2*Y)
    le("H4_Duhamel",0,eigmin(major-H))
    law,Yz=core.cond(e,m,n*k)
    zz,Hz,gz=dual(Yz,n,a)
    delta=float(g-law@gz)
    step=Hz-H
    eq("H5_gap",delta,law@tr((Yz+zz)@step@step))
    true_diff=anti(L,Yz-Y)-anti(H,zz-z)
    eq("H5_gradient",true_diff,anti(Yz+zz,step))
    le("H5_Jensen",0,delta)
    T=np.kron(np.eye(m),L)
    rem=P@V@P
    # Remove the bad-bad block exactly, even if L has small but positive eigenvalues.
    den=2-h[:,None]-h[None,:]
    filt=np.divide(1-np.outer(ph,ph),den,out=np.zeros_like(den),where=(1-np.outer(ph,ph))>0)
    lift=np.kron(np.eye(m),U)
    X=lift@((lift.conj().T@V@lift)*np.tile(filt,(m,m)))@lift.conj().T
    eq("H7",V-rem,anti(T,X))
    first,second,both=partial2(V,m,n,k)
    if l==0: pp,qq=r,max(m,n)
    elif l==1: pp,qq=4*max(1,1/a),4*max(1,1/a)
    else: pp,qq=8*max(1,1/a),8*max(1,1/a)
    le('H6_first',first,pp)
    le('H6_second',second,qq)
    le('H6_double',both,pp*qq)
    cx=partial2(X,m,n,k)
    le('H7_op',op(X),4)
    for key,f,b in zip(('i','j','ij'),cx,(pp,qq,pp*qq)):
        le('H7_'+key,f,1000*b)
    fullH=np.kron(np.eye(m),H)
    A=a*tr2(fullH@X,m,n,k)
    W=A+A.conj().T
    left=np.trace((V-rem)@C)-np.trace(W@Cr)
    Xcenter=X-np.kron(np.eye(m),tr1(X,m)/m)
    Pz,_=core.design(m)
    projected=compressed_score(Xcenter,Pz,m)
    right=(m+1)*(law@tr(projected@true_diff))
    eq("H8_exact",left,right)
    moment=(m+1)**2*(law@tr((Yz+zz)@projected@projected)).real
    le("H8_CS",abs(left)**2,4*delta*moment)
    ext=e+a*swap(np.kron(np.eye(n),tr2(e,m,n,k)),n,m,k)
    xx=Xcenter@Xcenter
    moment_bound=2*np.trace((Y+z)@tr1(xx,m)).real+np.trace(ext@xx).real
    le("H8_weighted",moment,moment_bound)
    le("H8_scale",moment,5000*pp*(1+a*qq))
    As=a*tr2(np.kron(np.eye(m),H@np.linalg.inv(eye+L))@V,m,n,k)
    # The right identity pieces integrate to (I+L)^(-1) V exactly.
    Ar=A-As
    if l==1:
        le("H11_exception",norm(As)**2,a*r)
        faithful=Ar+Ar.conj().T
    else:
        faithful=W
    if l>=2:
        eq("H10_left",p1@V,V)
        eq("H10_right",V@p1,V)
        scalar=op(tr1(As@As.conj().T,m))
        width_p=op(tr1(p1,m))
        width_q=op(tr2(p2,m,n,k))
        le("H11_historical_scalar",scalar,a*width_p*width_q)
    le("H11_norm",op(faithful)**2,3000*a*qq)
    le("H11_partial",op(tr1(faithful@faithful,m)),3000*a*pp*qq)
    le("H11_regular_forward",op(tr1(Ar.conj().T@Ar,m)),1000*a*pp*qq)
    le("H11_regular_reverse",op(tr1(Ar@Ar.conj().T,m)),1000*a*pp*qq)
    # Kadison and switching before continuing.
    eta_j=trlast(Y,n,k)
    eta_k=tr1(Y,n)
    Cj=e-swap(np.kron(eta_j,tr2(e,m,n,k)),n,m,k)
    term_i=tr2(swap(np.kron(eta_j,np.eye(m*k)),n,m,k)@rem,m,n,k)
    term_j=tr1(np.kron(eta_i,np.eye(n*k))@rem,m)
    eq("switch",tr(rem@(C-Cj)),tr(term_i@Cr)-tr(term_j@(Y-np.kron(eta_j,eta_k))))
    le("switch_i",op(tr1(term_i@term_i,m)),first)
    le("switch_j",op(tr1(term_j@term_j,n)),2/a)
    if a>=2:
        low=tr(p@(Y-np.kron(eta_j,eta_k))).real
        le("terminal",abs(tr(rem@C)),4*low)
    return rem,P,{"alpha":a,"rank":int(ph.sum()),"gap":delta,"retained":op(rem),
              "commutator":0 if p1 is None else norm(P@p1-p1@P),
              "scale":float(abs(left)**2/max(delta*pp*(1+a*qq),1e-14))}
def chain(e,m,n,k,r,kind,transfer=False):
    d=max(m,n)
    # c2=1/4. The effective K dimension may consist of multiple particles.
    eta=.125 if not transfer else .015625
    start=d*(r/d)**eta
    C=e-np.kron(trlast(e,m,n*k),tr1(e,m))
    V=core.sign(C)
    if r<m:
        mask=np.kron(np.diag([1]*r+[0]*(m-r)),np.eye(n*k))
        V=mask@V@mask
    out=[]
    p1=p2=None
    for l in range(1+math.ceil(math.log2(2*start))):
        a=2**l/start
        v,p,stats=layer(e,V,m,n,k,a,r,l,p1,p2)
        out.append(stats)
        V=swap(v,m,n,k)
        e=swap(e,m,n,k)
        p1,p2=swap(p,m,n,k),None if p1 is None else swap(p1,m,n,k)
        m,n=n,m
    return {"kind":kind,"r":r,"K":k,
            "layers":[{key:round(float(value),8) for key,value in l.items()} for l in out]}
def bellpair(d):
    # A-K_A, B-K_B. Perturbing with a generic mixed state makes the bad projections noncommuting.
    vec=np.zeros((d,d,d,d))
    for i,j in product2(d):
        vec[i,j,i,j]=1
    return core.pure(vec.reshape(-1))
def product2(d):
    return [(i,j) for i in range(d) for j in range(d)]
def removed():
    # Y_z = I/2 tensor R_z. H is constant, so the gap vanishes identically.
    # Dropping the change of Z gives a nonzero score on a maximally entangled i,K.
    pair=core.pure(np.eye(2).reshape(-1))
    e=swap(np.kron(np.eye(2)/2,pair),2,2,2)
    C=e-np.kron(trlast(e,2,4),tr1(e,2))
    V=core.sign(C)
    Y=tr1(e,2)
    z,H,g=dual(Y,2,1)
    law,Yz=core.cond(e,2,4)
    zz,Hz,gz=dual(Yz,2,1)
    eq("drop_Z_gap",g-law@gz,0)
    L=np.kron(np.eye(2),np.eye(4)-H)
    X=sylvester(L,V)
    W=tr2(anti(np.kron(np.eye(2),H),X),2,2,2)
    missing=tr(W@tr2(C,2,2,2)).real
    eq("drop_Z_positive",missing,trnorm_or_zero(C))
    assert missing>1
    return {"Jensen_gap":0,"without_Z_correction":round(float(missing),7)}
def trnorm_or_zero(x):
    return float(np.abs(np.linalg.eigvalsh(x)).sum())
def shadows():
    count=0
    for N in range(3,9):
        for k in range(2,N+1):
            family=[set(x) for x in combinations(range(N),k) if rng.random()<=.7]
            def boundary(F):
                return {tuple(sorted(S-{j})) for S in F for j in S}
            for a in range(k-1):
                summed=0
                for tup in combinations(range(N),a):
                    p=set(tup)
                    summed+=len(boundary([S-p for S in family if p<=S]))
                assert summed==math.comb(k-1,a)*len(boundary(family))
                count+=1
    return count
cases=[]
for m,n,k in ((2,2,2),(2,3,2),(3,3,3),(4,4,2),(5,3,2)):
    dim=m*n*k
    for r,rank in ((1,1),(m,2)):
        e=.97*core.positive(dim,rank)+.03*core.positive(dim)
        cases.append(chain(e,m,n,k,r,'initial'))
for d in (2,3):
    e=.84*bellpair(d)+.16*core.positive(d**4,rank=3)
    cases.append(chain(e,d,d,d*d,1,'entangled_auxiliary',True))
    cases.append(chain(e,d,d,d*d,d,'entangled_auxiliary',True))
e=.997*bellpair(3)+.003*core.positive(81,rank=6)
cases.append(chain(e,3,3,9,3,"near_Bell_terminal",True))
negative=removed()
assert max(x["commutator"] for c in cases for x in c["layers"])>.05
assert max(x["retained"] for c in cases for x in c["layers"] if x["alpha"]>=2)>.001
result={"seed":SEED,"numerical_tolerance":tol,"tests":dict(counts),
        "max_equality_residual":{k:float(f'{v:.5g}') for k,v in eqmax.items()},
        "max_ratio":{k:round(v,8) for k,v in lemax.items()},
        "shadow_checks":shadows(),"removed":negative,"cases":cases}
print(json.dumps(result,indent=2,sort_keys=True))
