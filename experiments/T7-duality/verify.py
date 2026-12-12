"""Outward-rounded finite certificates using only Python integers and Decimal.ln."""
from dataclasses import dataclass
from decimal import Decimal, localcontext
from functools import lru_cache
import csv
import json
import math

import numpy as np
from hierarchy import arithmetic, divisors, prefix_budget, Library
from run import GRID, OUT, truth_check
from solve import grouped_witness

S = 10**24


@dataclass(frozen=True)
class Interval:
    lo: int
    hi: int

    def __add__(self, other):
        other = box(other)
        return Interval(self.lo+other.lo,self.hi+other.hi)
    __radd__=__add__

    def __neg__(self):
        return Interval(-self.hi,-self.lo)

    def __sub__(self, other):
        return self + (-box(other))
    def __rsub__(self, other):
        return box(other) + (-self)

    def __mul__(self, other):
        other=box(other)
        values=(self.lo*other.lo,self.lo*other.hi,self.hi*other.lo,self.hi*other.hi)
        return Interval(min(values)//S,-((-max(values))//S))
    __rmul__=__mul__

    def __truediv__(self, other):
        other=box(other)
        if other.lo<=0<=other.hi:
            raise ZeroDivisionError("unverified interval pivot")
        return self * Interval((S*S)//other.hi,-((-S*S)//other.lo))

    def absolute(self):
        return Interval(0 if self.lo<=0<=self.hi else min(abs(self.lo),abs(self.hi)),
                        max(abs(self.lo),abs(self.hi)))

    def positive_part(self):
        return Interval(max(0,self.lo),max(0,self.hi))


def box(x):
    return x if isinstance(x,Interval) else Interval(int(x)*S,int(x)*S)


@lru_cache(maxsize=None)
def log_box(n):
    n=int(n)
    if n==1:
        return box(0)
    with localcontext() as ctx:
        ctx.prec=52
        v=int(Decimal(n).ln()*S)
    return Interval(v-1,v+2)


def solve_interval(matrix,rhs):
    z=[list(row)+[r] for row,r in zip(matrix,rhs)]
    for j in range(len(rhs)):
        k=max(range(j,len(rhs)),key=lambda a:abs(z[a][j].lo+z[a][j].hi))
        z[j],z[k]=z[k],z[j]
        p=z[j][j]
        z[j]=[v/p for v in z[j]]
        for k in range(len(rhs)):
            if k!=j:
                t=z[k][j]
                z[k]=[v-t*w for v,w in zip(z[k],z[j])]
    return [r[-1] for r in z]


def checked_prefix(y):
    B=prefix_budget(y)
    if y>=74:
        # Prove ceil choice using rational enclosures for pi and sqrt(y).
        with localcontext() as ctx:
            ctx.prec=52
            m=int(Decimal(y).sqrt()*S)
        pi=Interval(3141592653589793238462643,3141592653589793238462644)
        rhs=Interval(m-1,m+2)*log_box(y)*log_box(y)/(8*pi)
        assert (B-1)*S<rhs.lo and rhs.hi<=B*S
    return B


def check_small_prefix():
    _,base,_,_,_,_=arithmetic(73)
    v=box(0)
    for n in range(1,74):
        if base[n]:
            v+=log_box(base[n])
        assert (v-n).absolute().hi<=8*S


def c5_coefficients(t,cut,spf,mu):
    ds=divisors(t,spf)
    h=sum((int(mu[a])*log_box(t//a) for a in ds if a<=cut),box(0))
    c={d:sum(int(mu[a]) for a in divisors(t//d,spf) if a<=cut) for d in ds}
    return h,c


def closed_bound(N):
    X=N-1
    spf,base,mu,_,_,_=arithmetic(X)
    mid=N//2
    mass=X-checked_prefix(X)-(mid-1+checked_prefix(mid-1))
    vals=[]
    for i in range(mid,X+1):
        if base[i]:
            t=N-i
            h,c=c5_coefficients(t,max(2,math.isqrt(math.isqrt(X))),spf,mu)
            h-=sum((2*max(0,v)*log_box(base[d]) for d,v in c.items() if d<t and base[d]),box(0))
            vals.append((h,2*log_box(base[i])))
    # A rational threshold can be picked with floats; verify the resulting lower bound with intervals.
    low=sorted((g.lo/S,u.hi/S) for g,u in vals)
    remaining=mass
    tau=0.
    for cost,u in low:
        if remaining<=0:
            break
        tau=max(0.,cost)
        remaining-=u
    milli=round(1000*tau)
    T=box(milli)/1000
    z=T*mass-sum((u*(T-g).positive_part() for g,u in vals),box(0))
    factor=1 if base[mid] else 2
    # Round downward to a human-readable decimal with six fractional digits.
    return milli,mass,factor,(factor*z.lo*10**6//S)/10**6


def exact_eqs(N,w,kind):
    X=N-1
    spf,_,mu,_,_,_=arithmetic(X)
    cut=max(2,math.isqrt(math.isqrt(X)))
    result=[]
    stop=X if kind=="gold" else X-2
    for stage in (5,6):
        for l,r in ((0,X//2),(X//2,X)):
            value=box(0)
            for i in range(l+1,min(stop,r)+1):
                if w[i]==box(0):
                    continue
                t=N-i if kind=="gold" else i+2
                h,c=c5_coefficients(t,cut if stage==5 else 1,spf,mu)
                value+=w[i]*(h-sum((v*w[d] for d,v in c.items()),box(0)))
            result.append(value)
    acc=box(0)
    second=box(0)
    for d in range(1,X+1):
        acc+=(X//d)*w[d]-log_box(d)
        second+=(X//d)*log_box(d)*w[d]-log_box(d)*log_box(d)
        if w[d]!=box(0):
            second+=sum(((X//(d*b))*w[d]*w[b] for b in range(1,X//d+1)),box(0))
    return result+[acc,second]


def inequalities(lib,w,k,*,rank_one=True):
    """Check all inequalities. The l1 residue bound here implies each complex character rectangle."""
    X,N=lib.X,lib.N
    spf,base,mu,_,_,_=arithmetic(X)
    prefix=[box(0)]
    for i in range(1,X+1):
        cap=2*log_box(base[i]) if base[i] else box(0)
        assert 0<=w[i].lo<=w[i].hi
        if rank_one:
            assert w[i].hi<=cap.lo
        # The two-atom construction uses either log p, 0, or (1+m/5)log p with 0<=m<=5.
        prefix.append(prefix[-1]+w[i])
    assert (prefix[-1]-X).absolute().hi<=checked_prefix(X)*S
    for q in range(2,lib.Q+1):
        unit=[a for a in range(q) if math.gcd(q,a)==1]
        l1=box(0)
        root=math.isqrt(X)+int(math.isqrt(X)**2<X)
        for a in range(q):
            mass=sum(w[a:X+1:q],box(0))
            if a in unit:
                delta=(mass-box(X)/len(unit)).absolute()
                assert delta.hi<=2*root*S
                l1+=delta
            else:
                assert mass.hi<=X.bit_length()*S
        assert l1.hi<=2*root*(2*q-1).bit_length()*S
    ends={j*X//16 for j in range(1,17)} | {2**j for j in range(X.bit_length())}
    h=math.isqrt(X)
    for y in ends-{0}:
        assert (prefix[y]-y).absolute().hi<=checked_prefix(y)*S
        if y>=2*h:
            val=prefix[y]-prefix[y-h]
            assert (val-h).absolute().hi<=(checked_prefix(y)+checked_prefix(y-h))*S
            assert val.hi<=log_box(math.comb(y,h)).lo
    ii=range(1,X+1 if lib.kind=="gold" else X-1)
    target=lambda i: N-i if lib.kind=="gold" else i+2
    if rank_one:
        assert all(w[i].hi*w[target(i)].hi==0 for i in ii)
    R=max(3,math.isqrt(X))
    by_half=[box(0),box(0)]
    for i in range(1,X+1):
        rho=sum((int(mu[d])*(box(1)-log_box(d)/log_box(R)) for d in divisors(i,spf) if d<=R),box(0))
        by_half[int(i>X//2)]+=log_box(i)*(rho*rho+int(0<base[i]<=R))
    assert prefix[X//2].hi<=by_half[0].lo and (prefix[X]-prefix[X//2]).hi<=by_half[1].lo
    if k>=7:
        mixed=sum((int(mu[target(i)])*w[i] for i in ii),box(0))
        assert mixed.absolute().hi<=lib.audit["ck_bound"]*S


def pivot_indices(lib,p,x):
    from scipy import sparse
    a,b=p.pairs.T
    eq=np.flatnonzero(p.lo==p.hi)
    i=np.arange(len(a))
    G=sparse.csr_matrix((np.r_[x[b],x[a]],(np.r_[i,i],np.r_[a,b])),shape=(len(i),len(x)))
    J=(p.A+p.B@G)[eq].toarray()/p.scales[eq,None]
    blocked=set(a[a==b])
    chosen=[]
    for _ in eq:
        ids=[j for j in np.flatnonzero((x>1e-6)&(x<1-1e-6)) if j not in blocked]
        Q,_=np.linalg.qr(J[:,chosen])
        residual=J[:,ids]-Q@(Q.T@J[:,ids])
        j=ids[np.argmax(np.linalg.norm(residual,axis=0))]
        chosen.append(j)
        blocked.update(a[b==j])
        blocked.update(b[a==j])
        blocked.add(j)
    return list(map(int,lib.nodes[chosen]))


def verify_weight(data):
    lib=Library(data["N"],data["Q"],data["target"],data.get("support","pp"))
    X=lib.X
    w=[box(0) for _ in range(X+1)]
    for key,v in data["weight_numerators"].items():
        w[int(key)]=box(v)/data["denominator"]
    assert all(w[i].hi==0 or lib.pos[i]>=0 for i in range(1,X+1))
    correction=0
    piv=data["pivots"]
    k=data["k"]
    assert k in (4,5,6,7,8)
    expected=2*int(k>=5)+2*int(k>=6)+2*int(k>=8)
    assert len(set(piv))==len(piv)==expected and all(1<=i<=X and lib.pos[i]>=0 for i in piv)
    if piv:
        # Prove that the six equalities are affine in these variables on the chosen slice.
        # xy can only occur if y divides t(x), x divides t(y), or xy <= X.
        for a in piv:
            for b in piv:
                ta=lib.N-a if lib.kind=="gold" else a+2
                assert (ta>X or ta%b!=0) and (data["k"]<8 or a*b>X)
        v=exact_eqs(lib.N,w,lib.kind)[:len(piv)]
        cols=[]
        for j in piv:
            w[j]+=1
            cols.append([a-b for a,b in zip(exact_eqs(lib.N,w,lib.kind),v)])
            w[j]-=1
        delta=solve_interval(list(zip(*cols)),[-a for a in v])
        for j,d in zip(piv,delta):
            w[j]+=d
            correction=max(correction,d.absolute().hi/S)
        assert all(v.lo<=0<=v.hi for v in exact_eqs(lib.N,w,lib.kind)[:len(piv)])
    inequalities(lib,w,data["k"])
    return correction


def make_weight(N,k,support="pp"):
    lib=Library(N,12,support=support)
    truth_check(lib)
    p=lib.pack(k)
    f=grouped_witness(lib,p,tries=18)
    assert f.x is not None
    scale=10**12
    data=dict(N=N,Q=12,target="gold",support=support,k=k,denominator=scale,
              weight_numerators={str(int(n)):round(float(u*x)*scale)
                                 for n,u,x in zip(lib.nodes,lib.u,f.x) if x>0},
              pivots=pivot_indices(lib,p,f.x) if k>=5 else [])
    correction=verify_weight(data)
    path=OUT/f"certificate-{N}-C{k}.json"
    path.write_text(json.dumps(data,indent=2)+"\n")
    return correction


def early_grid():
    # Two atoms: paired small ends and paired large ends occupy opposite atoms.
    # An unpaired marginal may be increased in both atoms to replace a lost midpoint.
    with (OUT/"early-zero.csv").open("w") as out:
        wr=csv.writer(out)
        wr.writerow(("N","Q","target","deleted_midpoint","raised_unpaired","extra_tenths_of_cap"))
        for N in GRID:
            lib=Library(N,12)
            X=N-1
            base=arithmetic(X)[1]
            p=lib.pack(4)
            x=lib.truth.copy()
            mid=lib.pos[N//2]
            if mid>=0:
                x[mid]=0
            j=None
            inc=0
            if np.max(p.violation(p.A@x))>1e-8:
                free=[t for t,i in enumerate(lib.nodes) if base[N-i]==0 and i!=N//2]
                for t in free:
                    for m in range(1,6):
                        test=x.copy()
                        test[t]+=m/10
                        if np.max(p.violation(p.A@test))<1e-8:
                            j,inc=t,m
                            break
                    if j is not None:
                        break
                assert j is not None
            w=[log_box(b) if b else box(0) for b in base]
            w[N//2]=box(0)
            if j is not None:
                node=lib.nodes[j]
                assert base[N-node]==0
                w[node]=log_box(base[node])*(10+2*inc)/10
            inequalities(lib,w,4,rank_one=False)
            wr.writerow((N,12,"gold",int(mid>=0),lib.nodes[j] if j is not None else 0,inc))
            wr.writerow((N,12,"twins",0,0,0))


def check_reflected_exclusion():
    N=326
    lib=Library(N,12,"gold","reflected")
    _,base,mu,_,_,_=arithmetic(N-1)
    assert set(mu[N-lib.nodes])=={0,1}
    unsigned=sum((2*log_box(base[p]) for p in lib.nodes if mu[N-p]==0),box(0))
    mass=N-1-checked_prefix(N-1)
    assert mass==301 and unsigned.hi*1000<82592*S
    assert lib.audit["ck_bound"]==130 and mass*S-unsigned.hi>130*S
    print("verified reflected C7 exclusion at N=326")


if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--regenerate",action="store_true")
    args=parser.parse_args()
    check_small_prefix()
    check_reflected_exclusion()
    early_grid()
    if args.regenerate:
        for N,k in ((60,4),(98,8),(512,8),(326,6)):
            print("generated",N,k,make_weight(N,k,"reflected" if N==326 else "pp"))
    for N,k in ((60,4),(98,8),(326,6),(512,8)):
        path=OUT/f"certificate-{N}-C{k}.json"
        data=json.loads(path.read_text())
        assert (data["N"],data["k"],data["Q"],data["target"])==(N,k,12,"gold")
        assert data.get("support","pp")==("reflected" if N==326 else "pp")
        print("verified",path.name,verify_weight(data))
        if k==8:
            print("verified same weight at Q=32",N,verify_weight(dict(data,Q=32)))
    with (OUT/"closed-dual.csv").open("w") as out:
        wr=csv.writer(out)
        wr.writerow(("N","tau_times_1000","tail_mass_lower","multiplicity","signed_lower"))
        for N in GRID:
            wr.writerow((N,*closed_bound(N)))
