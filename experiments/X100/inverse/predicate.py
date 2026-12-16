#!/usr/bin/env python3
"""Small exact tests for ONE-PREDICATE, all integers are toy examples."""
from itertools import product
from math import gcd, isqrt
import json


def mark(B,K,y,d=1):
    if d <= 0 or y % d:
        return 0
    x = abs(y)//d
    if x == 0 or gcd(K,x) != 1:
        return 0
    p = 2
    while p*p <= x:
        if x%p:
            p += 1
            continue
        if not (p*p>B and p<=B) or x%(p*p)==0:
            return 0
        x //= p
        p += 1
    return int(x==1 or (x*x>B and x<=B))


def test_marks(B,K,limit):
    cases = ok = repeated = bad_without_mask = 0
    witness = None
    for x,y in product(range(-limit,limit+1),repeat=2):
        want = mark(B,K,x)*mark(B,K,y)
        g = gcd(x,y)
        if not g:
            continue
        got = 0
        wrong = 0
        for h in range(1,g+1):
            if g%h or not mark(B,K,h):
                continue
            got += mark(B,K*h,x*y,h*h)
            wrong += mark(B,K,x*y,h*h)
        assert want == got
        if wrong!=want:
            bad_without_mask+=1
            if witness is None:
                witness=dict(x=x,y=y,actual=want,without_mask=wrong)
        ok += got
        repeated += int(g>1 and got==1)
        cases += 1
    return dict(B=B,K=K,limit=limit,cases=cases,positive=ok,common=repeated,
                no_deleted_primes=bad_without_mask,first_failure=witness)


def masking(k):
    count = 0
    for S,d in product(range(-60,61),range(1,9)):
        for nfail in range(k+1):
            val=mark(11,7,(k+1)*S+nfail,(k+1)*d)
            assert val == (mark(11,7,S,d) if nfail==0 else 0)
            count+=1
    return count


def polynomial_design(t,q,m):
    k = 2*t+1
    assert q>=k and all(q%i for i in range(2,isqrt(q)+1))
    coeffs = []
    for i in range(m):
        coeffs.append([(i//q**j)%q for j in range(t+1)])
    def vanish(start):
        c=[1]
        for r in range(start,start+t):
            tmp=[0]*(len(c)+1)
            for j,a in enumerate(c):
                tmp[j]=(tmp[j]-r*a)%q
                tmp[j+1]=(tmp[j+1]+a)%q
            c=tmp
        return c
    heads=[vanish(0),vanish(t),[0]*(t+1)]
    coeffs=(heads+[c for c in coeffs if c not in heads])[:m]
    rows = [[sum(a*pow(x,j,q) for j,a in enumerate(c))%q for x in range(k)]
            for c in coeffs]
    peak = 0
    cover = 0
    for i,r in enumerate(rows):
        sets = set()
        for s in rows[:i]:
            I = frozenset(j for j in range(k) if s[j]==r[j])
            assert len(I)<=t
            sets.add(I)
            peak = max(peak,len(I))
        cover = max(cover,max((len(a|b) for a in sets for b in sets),default=0))
    assert cover == k-1
    return dict(t=t,k=k,q=q,outputs=m,largest_overlap=peak,
                quadratic_variable_count=cover)


if __name__ == '__main__':
    print(json.dumps(dict(
        design=[polynomial_design(2,5,125),polynomial_design(4,11,401)],
        masks=[masking(5),masking(9)],
        tests=[test_marks(7,1,60),test_marks(13,11,100)]),indent=2,sort_keys=True))
