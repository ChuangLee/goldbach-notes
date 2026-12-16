#!/usr/bin/env python3
"""Independent parity, address and point checks. Standard library only."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations,permutations
from math import factorial,prod,comb
from cycle93 import examples,chart,bezier,signed_peak
import json

def cycles(pi):
    # Labels are start-normalized at the smallest element in each cycle.
    seen=0
    for h in range(len(pi)):
        if (seen>>h)&1:continue
        P=[]
        while not seen&(1<<h):
            seen|=1<<h
            P.append(h)
            h=pi[h]
        yield tuple(P)

def parity(n,D):
    y=tuple(100+i for i in range(1,n+1))
    cutoff=(1-D)*sum(y)
    assert max(y)<D*sum(y)
    good=Counter()
    bad=Counter()
    principal=0
    total=0
    for pi in permutations(range(n)):
        C=tuple(cycles(pi))
        principal+=int(len(C)==1)
        s=(-1)**(len(C)+1)
        for r in range(len(C)+1):
            for A in combinations(C,r):
                total+=1
                u=sum(y[i] for cycle in A for i in cycle)
                if u<=cutoff:
                    good[A]+=s
                elif sum(map(len,A))==n-1:
                    bad[A]+=s
    assert len(good)>0 and not any(good.values())
    assert principal==factorial(n-1)
    assert len(bad)==factorial(n) and all(abs(x)==1 for x in bad.values())
    return dict(n=n,D=str(D),labeled_choices=total,readable_addresses=len(good),
                one_hidden_atom_failures=len(bad))

def compositions(n,k):
    for breaks in combinations(range(1,n),k-1):
        t=(0,)+breaks+(n,)
        yield [b-a for a,b in zip(t,t[1:])]

def atom(x,j,D,eta):
    return x*sum((-1)**r*comb(j,r)*z**(j-1)
                 for r in range(j+1) if (z:=x-j*eta-r*(D-eta))>0)

def single(t,n,D,eta=F(0)):
    return factorial(n)*sum(prod(atom(x,j,D,eta)/factorial(j)
                for x,j in zip(t,J)) for J in compositions(n,len(t)))

def data(D,A):
    N=len(A)-1
    p=signed_peak(D,A)
    gap=F(1,10**8)
    checked=0
    for eta in (F(0),gap):
        assert signed_peak(D,A,eta)==sum(a*single((F(1),),n,D,eta)
                            for n,a in enumerate(A) if a)
    for k in range(2,N+1):
        for m in range(4):
            for V in chart(k,D,m):
                t=tuple(sum(col)/k for col in zip(*V))
                u=F(0)
                for n,a in enumerate(A):
                    if not a:continue
                    b=single(t,n,D)
                    c=single(t,n,D,gap)
                    assert 0<=b-c<=gap*n*(2*n-1)
                    u+=a*b
                assert abs(u)<=bezier(V,D,m,A)[0]
                checked+=1
    # No signed mixing, a single minimal order.  A non-P point
    # strictly inside a continuous chamber exceeds the P normalization.
    n=next(i for i,a in enumerate(A) if a)
    t=(F(7,20),F(13,20)) if D==F(3,8) else (F(9,20),F(11,20))
    ratio=single(t,n,D)/single((F(1),),n,D)
    assert ratio>1
    return dict(D=str(D),checked_interiors=checked,single_order=n,
                test_point=list(map(str,t)),single_ratio=str(ratio))

if __name__=='__main__':
    assert __debug__
    print(json.dumps(dict(parity=[parity(n,F(3,8) if n==3 else F(1,3))
                                   for n in range(3,9)],
                           points=[data(D,A) for D,A in examples]),indent=2))
