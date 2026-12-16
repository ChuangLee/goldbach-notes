#!/usr/bin/env python3
"""Rational upper and lower sums for the norm of sigma, and direct split checks."""
from itertools import combinations
from collections import Counter
from math import prod
import json

Q=10**15
def log_bounds(A,B):
    """Return bounds for Q log(A/B) with integer outward rounding."""
    assert B<=A<=3*B
    a=A-B;b=A+B
    x=a;y=b
    lo=0
    for j in range(24):
        lo+=2*Q*x//((2*j+1)*y)
        x*=a*a
        y*=b*b
    # z<=1/2, so the scaled tail is at most Q*8/(3*49*2**49).
    assert Q*8<3*49*2**49
    return lo,lo+25

def norm(N=96000):
    assert N%750==0
    c=N//3
    h=N*57//125
    lo=hi=0
    for i in range(c,N//2):
        a=log_bounds(c,2*c-i)[0]
        b=log_bounds(c,2*c-i-1)[1]
        d=e=Q
        if i>=h:
            d=log_bounds(c,i+1-c)[0]
            e=log_bounds(c,i-c)[1]
        lo+=2*N*a*d//((i+1)*(N-i-1)*Q)
        hi+=-(-2*N*b*e//(i*(N-i)*Q))
    rem=Q**2-2*hi*Q-hi*hi
    assert rem>9*Q**2//100
    return dict(N=N,unit=Q,norm_lower=lo,norm_upper=hi,gap_lower=rem//Q,
                mass55_lower=rem//(Q*24**2))

pairs=[frozenset(p) for p in combinations(range(5),2)]
triples=[frozenset(range(5))-p for p in pairs]
def tau(t):
    N=sum(t)
    E=[p for p in pairs if 3*sum(t[i] for i in p)>N and 2*sum(t[i] for i in p)<N]
    M=[p for p in pairs if 2*sum(t[i] for i in p)>N]
    e=sum(not p&q for p,q in combinations(E,2))
    extra=sum(sum(not p&q for q in E)-1 for p in M
              if 125*sum(t[i] for i in p)<68*N)
    return 2*(e+len(M)-3+extra)

def split_value(t):
    """Expand all ordered splits of balanced threes on five labelled pieces."""
    N=sum(t)
    charge=-sum((-1)**k for k in range(6) for X in combinations(t,k)
                if 2*sum(X)<N)
    for p,q in combinations(pairs,2):
        if p&q:continue
        x=sum(t[i] for i in p);y=sum(t[i] for i in q)
        if 3*min(x,y)>N and 2*max(x,y)<N:charge+=2
    for f in triples:
        s=sum(t[i] for i in f)
        if 125*s>57*N and 2*s<N:
            charge-=2  # one three-way split
            for i in f:
                if 3*(s-t[i])>N:charge+=2  # two consecutive two-way splits
    return charge

def shapes(n,k,top=1):
    if k==1:
        if n>=top:yield (n,)
    else:
        for i in range(top,n//k+1):
            for rest in shapes(n-i,k-1,i):yield (i,)+rest

def check(n):
    assert n%2 and n%3 and n%125
    hist=Counter()
    for t in shapes(n,5):
        if 3*t[-1]>=n:continue
        v=tau(t)
        assert 0<=v<=24 and v==split_value(t)
        hist[v]+=1
    assert min(hist)==0 and max(hist)==24
    return dict(denominator=n,count=sum(hist.values()),histogram=dict(sorted(hist.items())))

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions.')
    print(json.dumps(dict(bounds=norm(),checks=[check(n) for n in (47,71,103)]),indent=2))
