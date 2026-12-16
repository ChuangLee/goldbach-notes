#!/usr/bin/env python3
"""Independent integer majorant for FIVE. Full arrangements in dimensions 1 to 3."""
from fractions import Fraction as F
from itertools import combinations
from math import factorial,prod
from functools import lru_cache
import json,sys

A,B,C,D,L,Q=F(4,15),F(3,8),F(11,24),F(1,3),F(1,15),F(7,9)
U=1<<52
S=1<<68
def dot(v,w):return sum(x*y for x,y in zip(v,w))
def det(a):
    if len(a)==1:return a[0][0]
    if len(a)==2:return a[0][0]*a[1][1]-a[0][1]*a[1][0]
    return sum((-1)**i*x*det([w[:i]+w[i+1:] for w in a[1:]]) for i,x in enumerate(a[0]) if x)
def vertex(H):
    n=len(H)+1
    v=[(-1)**i*det([w[:i]+w[i+1:] for w in H]) for i in range(n)]
    s=sum(v)
    if s:return tuple(F(a,s) for a in v)
def atlas(k):
    # Homogeneous halfspaces, sum of coordinates is one.
    def p(r,*ids):
        return tuple(ids.count(j)*r.denominator-r.numerator for j in range(k))
    order=[tuple(int(i+1==j)-int(i==j) for j in range(k)) for i in range(k-1)]
    base=[p(L,0)]+order
    if k==2:
        cuts=[p(a,0) for a in (A,D,B,C)]
    elif k==3:
        cuts=[p(a,i) for a,i in ((A,0),(D,0),(D,1),(D,2),(B,1),(B,2),(C,2),(1-C,2))]
        cuts.extend(p(Q,0,0,i) for i in [1,2])
    else:
        cuts=[p(A,i) for i in range(4)]+[p(D,2),p(D,3),p(B,3)]
        cuts.extend(p(C,i,j) for i,j in combinations(range(4),2))
        cuts.extend(p(Q,i,i,3) for i in range(3))
    H=base+cuts
    V=set()
    for J in combinations(H,k-1):
        v=vertex(J)
        if v and all(dot(e,v)>=0 for e in base):V.add(v)
    V=sorted(V)
    P=frozenset(range(len(V)))
    faces=[frozenset(i for i in P if dot(e,V[i])==0) for e in H]
    ge=[frozenset(i for i in P if dot(e,V[i])>=0) for e in H]
    def chambers(I,j):
        if len(I)<k:return
        if j==len(H):
            yield I
            return
        X=I&ge[j];Y=(I-ge[j])|(I&faces[j])
        if len(X)==len(I) or len(Y)==len(I):yield from chambers(I,j+1)
        else:
            yield from chambers(X,j+1)
            yield from chambers(Y,j+1)
    def pulling(I,d):
        if len(I)<d+1:return
        if len(I)==d+1:
            yield tuple(V[i] for i in sorted(I))
            return
        p=min(I)
        Fs=sorted(set(I&f for f in faces if p not in f and len(I&f)>=d),key=sorted)
        for R in Fs:
            for W in pulling(R,d-1):
                yield (V[p],)+W
    for I in chambers(P,len(base)):
        for W in pulling(I,k-1):
            volume=abs(det(W))/factorial(k-1)
            if not volume:continue
            assert all(min(dot(f,v) for v in W)>=0 or max(dot(f,v) for v in W)<=0 for f in H)
            yield W,volume

def dual(x):
    k=len(x)
    b=lambda y:y<=B
    c=lambda y:C<y<1-C
    long=sum(t>=D for t in x)
    if k==2:
        if long==1:return 0,-int(x[0]>A)
        return 1,-3*int(x[0]>B)+int(c(x[0]))
    if k==3:
        if long==1:return 2,3*b(x[2])+int(c(x[2]))
        if long==2:return 3,3*sum(t<=B and t+2*x[0]>=Q for t in x[1:])-2*int(x[0]>A)
    if k==4:
        if long==0:
            return 4,2*sum(z>A for z in x)-6+sum(c(x[0]+t) for t in x[1:])
        if long==1:
            return 5,3*b(x[3])*(1-sum(2*z+x[3]<Q for z in x[:-1]))
    return 0,0

def integrate(W,k,depth):
    # Lower and upper coordinates of vertices carried independently.
    # For either rounding the average over the simplex is bounded above by
    # the vertex secant and below by evaluation at the centroid.
    V=tuple(tuple(int(q*U) for q in v) for v in W)
    E=list(combinations(range(k),2))
    numer=S*U**k
    def calc(V,h):
        if not h:
            hi=sum((numer-1)//prod(v)+1 for v in V)
            # True vertex coordinates <= lower rounded +(depth+1) ulps.
            lo=numer*k**(k+1)//prod(sum(t)+k*(depth+1) for t in zip(*V))
            return lo,hi
        i,j=max(E,key=lambda e:sum((x-y)**2 for x,y in zip(V[e[0]],V[e[1]])))
        m=tuple((x+y)//2 for x,y in zip(V[i],V[j]))
        a,b=calc(V[:i]+(m,)+V[i+1:],h-1)
        c,d=calc(V[:j]+(m,)+V[j+1:],h-1)
        return a+c,b+d
    a,b=calc(V,depth)
    q=k*S*2**depth
    assert 0<a<=b
    return F(a,q),F(b,q)
def case(depth):
    lo=[F(0)]*6;hi=[F(0)]*6;ns=[];counts=[0]*6
    for k in (2,3,4):
        vol=F(0);ct=0
        for W,v in atlas(k):
            vol+=v;ct+=1
            x=tuple(sum(t)/k for t in zip(*W))
            j,z=dual(x)
            if not z:continue
            counts[j]+=1
            a,b=integrate(W,k,depth)
            lo[j]+=v*F(2*abs(z),5)*a;hi[j]+=v*F(2*abs(z),5)*b
        assert vol==(1-k*L)**(k-1)/factorial(k)/factorial(k-1),(vol,k)
        ns.append(ct)
    lower=[x*10**12//1 for x in lo]
    upper=[-(-x*10**12//1) for x in hi]
    return dict(depth=depth,simplices=ns,nonzero=counts,lower_e12=lower,upper_e12=upper,sum_lower=sum(lower),sum_upper=sum(upper))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    for d in map(int,sys.argv[1:] or [8]):print(json.dumps(case(d)),flush=True)
