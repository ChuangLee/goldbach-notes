#!/usr/bin/env python3
"""Two independent short-mark evaluations on the rational simplex. No optimizer."""
from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import factorial,prod
from fractions import Fraction
import json
from box98 import shapes

def dual(t):
    """Z(t) in units of 2/5. All lengths are positive integers of the same scale."""
    n=sum(t)
    t=tuple(sorted(t))
    a=lambda x:15*x>4*n
    b=lambda x:8*x<=3*n
    c=lambda x:11*n<24*x<13*n
    small=lambda y:3*y<n
    k=len(t)
    l=sum(not small(x) for x in t)
    if k==2:
        x,y=t
        return -int(a(x)) if l==1 else int(c(x))-3*int(not b(x))
    if k==3:
        x,y,z=t
        if l==1:return 3*b(z)+int(c(z))
        if l==2:return 3*sum(b(v) and 9*(2*x+v)>=7*n for v in (y,z))-2*a(x)
    if k==4:
        x,y,z,w=t
        if l==0:return -6+2*sum(map(a,t))+sum(c(x+v) for v in (y,z,w))
        if l==1 and b(w):return 3*(1-sum(9*(2*v+w)<7*n for v in (x,y,z)))
    return 0

def subsets(t,k):
    return Counter(combinations(t,k)).items()

def compile_short(n, d, target):
    """Total n, residual at least d. Callable reuse on every layer; labels have multiplicity."""
    @lru_cache(None)
    def coeff(r):
        m=n-sum(r)
        if m<d or (r and r[-1]>m):
            return 0
        t=r+(m,)
        lower=sum(v*coeff(s) for k in range(len(r)) for s,v in subsets(t,k))
        return (Fraction(target(t))-lower)/t.count(m)
    def run(t):
        return sum(v*coeff(s) for k in range(len(t)) for s,v in subsets(t,k))
    return coeff,run

def signs(n,d):
    @lru_cache(None)
    def log(x):
        if sum(x)<d:return int(len(x)==1)
        # Fix the first atom in the distinguished block; sum over the other part.
        m=len(x)
        return -sum(log((x[0],)+tuple(x[i] for i in range(1,m) if i not in J))
                    for r in range(1,m) for J in combinations(range(1,m),r)
                    if sum(x[i] for i in J)<d)
    @lru_cache(None)
    def rows(x):
        if not x:return {():1}
        ans=Counter()
        for r in range(len(x)):
            for J in combinations(range(1,len(x)),r):
                a=(x[0],)+tuple(x[i] for i in J)
                z=log(a)
                if z:
                    rest=tuple(x[i] for i in range(1,len(x)) if i not in J)
                    for s,q in rows(rest).items():ans[tuple(sorted(s+(sum(a),)))]+=z*q
        return {s:v for s,v in ans.items() if v}
    return rows

def verify(n,check_log=True):
    d=(n+2)//3
    Z=lambda t:5*int(len(t)==1)-2*dual(t)
    coeff,run=compile_short(n,d,Z)
    rel=signs(n,d)
    count=Counter();check=Counter();top=Counter()
    for k in range(1,6):
        for t in shapes(n,k):
            assert run(t)==Z(t),(t,run(t),Z(t))
            count[k]+=1
            if dual(t):assert min(t)*15>=n
            if t[-1]<d:
                check[k]+=1
                if check_log:
                    terms=rel(t)
                    assert sum(v*Z(s) for s,v in terms.items())==0,(terms,t)
                    if k==5:
                        z=sum(3*(x+y)<n for x,y in combinations(t,2))
                        assert terms.get((n,),0)==6*(4-z)
    # A hold-out: the first depth-six residual, unseen by the synthesis.
    use=lambda t:Z(t) if len(t)<=5 else 0
    bad=None
    for t in shapes(n,6):
        if t[-1]>=d:continue
        test=run(t)-use(t)
        top[str(test)]+=1
        if bad is None and test:
            bad=[t,str(test),sum(v*Z(s) for s,v in rel(t).items())]
            assert test==-bad[-1]
    return dict(grid=n,checks=dict(count),small=dict(check),six_profile=dict(sorted(top.items())),first_failure=bad)
if __name__=='__main__':
    print(json.dumps([verify(n) for n in (18,31,43,60,73,89)],indent=2))
