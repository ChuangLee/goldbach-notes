"""Independent integer examples. Only the location of support is arithmetic.
Finite diagnostics use unit prime indicators on both legs, with no log factors.
"""
import json
from math import gcd, isqrt, prod
from bisect import bisect_left, bisect_right
from fractions import Fraction as Q
from pathlib import Path
import sys

A = (29, 31)
H = 32
Y = 31
B = H*prod(A)
CENTRES = (1048576, 314158)


def sieve(n):
    f = bytearray([1])*(n+1)
    f[0:2] = b'\x00\x00'
    for p in range(2, isqrt(n)+1):
        if f[p]:
            f[p*p::p] = bytes(1+(n-p*p)//p)
    return f


def audit(n, cap_two=False):
    P = sieve(n)
    small = prod(i for i in range(2,Y+1) if P[i])
    rows = [x for x in range((n+2)//3, 2*n//3+1) if P[x]]
    pp = [x for x in rows if P[n-x]]
    spare = [x for x in rows if not P[n-x] and gcd(n-x,small)==1]
    total_pp=len(pp)
    if cap_two:
        pp=pp[:len(spare)]
    p, s = len(pp), len(spare)
    assert p and s
    # Integer units 1/s. The true table has numerator s everywhere.
    delta = {x:-s for x in pp}
    delta.update({x:p for x in spare})
    assert sum(delta.values())==0
    assert all(gcd(n-x,small)==1 for x in delta)
    assert all(sum(z for x,z in delta.items() if gcd(n-x,d)==1)==0 for d in range(1,Y+1))
    # Same-side quadratic score with exact finite rough cut U.
    score_drop = Q(sum(s*s-(2*s*(s+z)-(s+z)**2) for x,z in delta.items()),s*s)
    assert score_drop==p+Q(p*p,s)
    # Diagonal finite expectation and within-bin reset. b = -x (mod a).
    assert all(gcd(a,H)==1 and B%(a*H)==0 for a in A)
    for a in A:
        for x in pp[:1]+spare[:1]:
            actual = sum(sum(P[n-x-b%H+t] for t in range(H))
                         for b in range((-x)%a,B,a))
            assert Q(a*actual,B*H)==Q(sum(P[n-x-r+t] for r in range(H) for t in range(H)),H*H)
    reset = Q(sum(z*sum((H-abs(t))*P[n-x+t] for t in range(1-H,H))
                  for x,z in delta.items()),s*H*H)
    off = {}
    for a,c in (A,A[::-1]):
        d = abs(a-c)
        classes = [[t for t in range(r,n+1,d) if P[t]] for r in range(d)]
        tot = 0
        for x,z in delta.items():
            lo,hi=(x+a-1)//a,(x+B-1)//a
            left,right=sorted((n-x+(a-c)*lo,n-x+(a-c)*hi))
            assert 0 < left <= right <= n
            hits=classes[(n-x)%d]
            count=bisect_right(hits,right)-bisect_left(hits,left)
            if x in (pp[0],spare[0]):
                assert count==sum(P[n+b-c*((x+b)//a)] for b in range((-x)%a,B,a))
            tot+=z*count
        off[str((a,c))] = str(Q(a*tot,s*B))
    return dict(N=n, prime_rows=len(rows), pp=total_pp, removed_pp=p, cap_two=cap_two, rough_composite=s, cap=str(1+Q(p,s)),
                preserved_marked=True, preserved_M_1_to_Y=True, first_move=[pp[0],spare[0]],
                exact_diagonal_change=-p, reset_change=str(reset), offdiag_changes=off,
                same_side_score_drop=str(score_drop))


if __name__=='__main__':
    result = dict(labels=A,H=H,B=B,Y=Y,units="unit primes, changes measured as a/B times raw sum, no division by N",
                  rule="delete all PP, add pp/rough_composite to each eligible prime row",
                  examples=[audit(n) for n in CENTRES]+[audit(CENTRES[-1],True)])
    text = json.dumps(result,indent=2,ensure_ascii=False)+"\n"
    path = Path(__file__).resolve().parents[1]/"window.json"
    if "--write" in sys.argv:
        path.write_text(text)
    else:
        assert text==path.read_text()
    print(text,end="")
