"""Finite certificates for HIGH, FACTOR, BOTH. Uses rational arithmetic except in real prime examples."""
from fractions import Fraction as F
from itertools import product, combinations
from collections import Counter
from functools import lru_cache
from math import gcd,log,prod
import json
from check93 import prime,near

def complete(q):
    fac=[p for p in range(2,q+1) if prime(p) and q%p==0]
    assert prod(fac)==q
    units=[x for x in range(q) if gcd(x,q)==1]
    assert sorted({(m*x)%q for x in units for m in units})==units
    vals=[Counter((h*x+y+pow(x*y,-1,q))%q for x in units for y in units) for h in range(q)]
    for b in units:
        poly=[0]*q
        for h in range(q):
            for x,u in vals[h].items():
                for y,v in vals[h*b%q].items(): poly[(x-y)%q]+=u*v
        poly[0]-=q*prod((b%p==1)*p*p-p-1 for p in fac)
        for p in fac:
            for j in range(q):
                if j%p==p-1:
                    c=poly[j]
                    for k in range(0,q,q//p):poly[(j+k)%q]-=c
        assert not any(poly),(q,b,poly)
    return len(units)

def admissible(left,right,A,B,mode):
    n=sum(left)
    a=sum(A);m=n-a;y=n-B
    if max(A)>y or 2*y<a: return True
    for r in A:
        if 3*y+r<2*a and 5*y-2*r<2*a and 7*y<4*a: return True
        if 9*y-2*r<4*a and 13*y+2*r<8*a and 3*y<4*r and 5*y-2*r<2*a: return True
    if mode=="free":return False
    group=list(right);group.remove(B)
    vs={0}
    for t in group:vs.update([v+t for v in vs])
    return any(4*y-2*a-(m if mode=="both" else 0)<v<2*a-3*y for v in vs)

def directions(s):
    yield s
    yield s[::-1]

@lru_cache(None)
def choices(shape,mode="both",rho=4):
    ans=0
    for t,w in directions(shape):
        for A in combinations(t,3):
            if min(A)<rho: continue
            for b in w:
                if b>=rho and admissible(t,w,A,b,mode):ans+=6
    return ans

def physical(left,right):
    A=[near(t,42) for t in left];B=[near(t,42) for t in right]
    assert len(set(A+B))==len(A+B)
    u=tuple(log(p)/log(prod(A)) for p in A); w=tuple(log(p)/log(prod(B)) for p in B)
    assert prod(A)+prod(B)>0 and (prod(A)+prod(B))%2==0
    return dict(N=str(prod(A)+prod(B)),A=A,B=B,left=u,right=w,
                free=choices((u,w),"free",0),factor=choices((u,w),"factor",0),both=choices((u,w),"both",0))

def partitions(n,bottom=1):
    if n==0: yield ();return
    for i in range(bottom,n+1):
        for t in partitions(n-i,i): yield (i,)+t

def diff(group,delta=1,eta=2):
    # Integral grid, f=1 up to delta, zero from eta, linear between.
    v=[1]+[0]*(eta-1)
    for m in group:
        for j in range(eta-1,m-1,-1):v[j]-=v[j-m]
    return sum(x*min(eta-delta,eta-j) for j,x in enumerate(v))

def potential(t,d=1):return sum(min(u,d) for u in t)

@lru_cache(None)
def profiles(t,slots):
    out=Counter()
    for marks in product(range(slots+1),repeat=len(t)):
        blocks=[[] for k in range(slots+1)]
        for m,h in zip(t,marks):blocks[h].append(m)
        A=tuple(sum(block) for block in blocks[1:])
        if min(A)<4:continue
        weight=prod(diff(block) for block in blocks[1:])
        if weight:
            z=tuple(sorted(blocks[0]+list(A)))
            assert len(z)==len(t) or potential(z)<potential(t)
            out[(z,A)]+=weight
    return [(z,a,v) for (z,a),v in out.items() if v]

@lru_cache(None)
def expansion(shape):
    R=Counter()
    for i,(t,w) in enumerate(directions(shape)):
        for z,A,x in profiles(t,3):
            for r,(b,),y in profiles(w,1):
                if min(len(z),len(r))<3 or len(z)+len(r)<7: continue
                if not admissible(z,r,A,b,'both'):continue
                s=(r,z) if i else (z,r)
                R[s]+=x*y
    E={s:F(v,choices(s)) for s,v in R.items() if v}
    assert E.get(shape,0)==int(choices(shape)>0)
    return E

def raw(shape):
    return sum(((-1)**k)*(j+1)*v*v for k,a in enumerate(shape) for j,v in enumerate(a))
@lru_cache(None)
def powers(shape):
    poly=Counter({0:raw(shape)})
    for s,q in expansion(shape).items():
        if s==shape:continue
        assert sum(map(potential,s))<sum(map(potential,shape))
        for k,c in powers(s).items():poly[k+1]-=q*c
    return poly

def inverse(s):
    c=sum(powers(s).values())
    read=sum(v*sum(powers(z).values()) for z,v in expansion(s).items())
    h=int(choices(s)>0)
    assert raw(s)-read==(1-h)*c
    return dict(shape=s,target=raw(s),h=h,C=str(c),EC=str(read),remainder=str(raw(s)-read),degree=max(powers(s)),entries=len(expansion(s)))

def run():
    qs=(2,3,5,6,7,10,14,15,21,30)
    row1=physical((.18,.25,.27,.30),(.156,.162,.174,.508))
    row2=physical((.27,.341,.389),(.273,.291,.436))
    assert row1['both'] and not row1['free'] and not row1['factor']
    assert row2['factor'] and not row2['free']
    shapes=[((4,4,5,5),(4,4,5,5)),((1,1,2,2,4,8),(1,1,2,5,9)),((2,2,3,4,7),(1,2,3,4,8)),
        ((3,4,5,6),(2,2,2,3,9)),((4,5,9),(1,2,2,4,9)),((1,1,4,5,7),(1,1,2,2,2,10))]
    certs=[inverse(s) for s in shapes]
    total=active=0
    for d,e in ((1,2),(2,5),(4,6),(6,8)):
        for n in range(d+e+1,33):
            for t in partitions(n):
                if len(t)<2:continue
                total+=1
                if diff(t,d,e):
                    assert potential(t,d)>=2*d
                    active+=1
    return dict(complete=sum(complete(q) for q in qs),different_moduli=sum(1 for a,b in combinations(qs,2)
        if set(F(x,a) for x in range(a) if gcd(x,a)==1).isdisjoint(F(x,b) for x in range(b) if gcd(x,b)==1)),
        potential_checks=total,nonzero=active,rows=[row1,row2],inverse=certs,computed_shapes=expansion.cache_info().currsize)
if __name__=='__main__':print(json.dumps(run(),indent=2))
