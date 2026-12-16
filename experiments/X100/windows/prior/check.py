"""Exact small checks of the lift identities. Uses Python >= 3.8."""
from itertools import combinations
from math import gcd, isqrt, factorial, log, sqrt
from collections import defaultdict
import json


def primes(u):
    keep = bytearray(b'\1') * (u + 1)
    keep[:2] = b'\0\0'
    for p in range(2, isqrt(u)+1):
        if keep[p]:
            keep[p*p::p] = b'\0' * ((u-p*p)//p + 1)
    return [p for p in range(2, u+1) if keep[p]]


def distinct(m, a, r):
    prev, cur = 1, a
    for j in range(2, r+1):
        prev, cur = cur, a * cur - (j-1) * (m-j+2) * prev
    return cur


def run(q, x, B, k):
    p = primes(min(B, x))
    p = [j for j in p if j*j > B and gcd(j,q)==1]
    accepted = set()
    def rec(n, i):
        assert n not in accepted
        accepted.add(n)
        for j in range(i,len(p)):
            if n*p[j] > x:
                break
            rec(n*p[j], j+1)
    rec(1,0)
    r = 2*k
    fibers = defaultdict(list)
    for n in sorted(accepted):
        fibers[n%q].append(n)
    D = high = via_shifts = 0
    mx = (0,0)
    for u, ns in fibers.items():
        a = sum((-1)**(n//q) for n in ns)
        mx = max(mx, (abs(a), u))
        high += a ** r
        m = len(ns)
        dr = distinct(m,a,r)
        D += dr
        if abs(a) >= 2*r * sqrt(m):
            assert 2*dr >= a**r
        else:
            assert abs(dr) <= (4*r)**r * m**k
        witness = 0
        for subset in combinations(ns,r):
            witness += (-1)**sum(n//q for n in subset)
            if (x//q)**(r-1) < q:
                prod = 1
                for n in subset:
                    prod *= n
                assert isqrt(prod)**2 != prod
        assert dr == witness * factorial(r)
    for hs in combinations(range(1,(x-1)//q+1), r-1):
        count = sum(all(n + q*j in accepted for j in hs)
                    for n in accepted if n <= x-hs[-1]*q)
        via_shifts += (-1)**sum(hs) * count
    assert D == via_shifts * factorial(r)
    W = sqrt(log(q)*log(log(q)))
    return dict(q=q,x=x,B=B,k=k,scale=log(B)/W,whole=True,
                in_range=(3*W<=log(B)<=6*W and q <= x <= q**2.05 and
                          q%2==0 and q//(q&-q)<=q**(1/40000)),
                full_rank_zone=(x/q)**(r-1)<q,points=len(accepted),
                ordered_distinct=D,anchored=via_shifts,moment_sum=high,
                max_abs=mx[0],max_a=mx[1],witness=fibers[mx[1]])


def composite_fiber():
    # The band is native and forces actual products of two distinct large primes.
    q, B, t = 2**40, 2**42, 12
    W = sqrt(log(q)*log(log(q)))
    assert 3*W <= log(B) <= 6*W
    ps = primes(isqrt(t*q))
    p,r = [p for p in ps if p*p > B][:2]
    a = p*r%q
    def fac(n):
        for d in ps:
            if d*d > n:
                break
            if n%d == 0:
                if d*d <= B:
                    return None
                j = n//d
                # A remaining composite would force n >= d^3 > tq.
                assert d**3 > t*q
                return [d,j] if d != j and j <= B else None
        return [n] if n <= B and n*n > B else None
    ns = [[j,fac(q*j+a)] for j in range(t)]
    good = [row for row in ns if row[1] is not None]
    assert any(len(row[1]) == 2 for row in good)
    return dict(whole=False,q=q,B=B,x=t*q,a=a,in_range=True,
                scale=log(B)/W,lifts_and_factors=good,
                lift_difference=sum((-1)**j for j,f in good))


def square_obstruction():
    # Smallest nontrivial cycle sought only in this toy universe.
    for q in [8,16,32]:
        for B in [41,67,101]:
            ps = [p for p in primes(B) if p*p>B]
            for u,v,w,z in combinations(ps,4):
                for ns in [[u*w,u*z,v*w,v*z],[u*v,u*z,w*v,w*z]]:
                    if len({n%q for n in ns})==1:
                        prod = ns[0]*ns[1]*ns[2]*ns[3]
                        assert isqrt(prod)**2 == prod
                        return dict(in_range=False,q=q,B=B,ns=ns,
                                    products_sqrt=isqrt(prod))
    raise ValueError('no cycle')


if __name__=='__main__':
    data = [run(2**12,5*2**12+31,2**19,2),
            run(2**14,7*2**14,2**22,2),
            run(2**10,9*2**10-1,61,2),
            run(3*2**10,7*3*2**10,113,2),
            composite_fiber(),square_obstruction()]
    print(json.dumps(data,indent=2))
