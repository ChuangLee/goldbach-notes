"""Exact finite arithmetic replay for WINDOW (2)–(4), theta=2/3.

Only the search uses rounding to locate a box. All certified comparisons,
including primality, actual products, window, and marker support, use integers.
"""
from bisect import bisect_left, bisect_right
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from math import gcd, isqrt, prod
from pathlib import Path
import json


@lru_cache(None)
def prime(n):
    if n <= 3:
        return n >= 2
    if n % 2 == 0 or n % 3 == 0 or pow(2, n-1, n) != 1:
        return False
    for k in range(5, isqrt(n)+1, 6):
        if n % k == 0 or n % (k+2) == 0:
            return False
    return True


def divisions(lo, hi, M, x):
    k = lo+(x-lo) % M
    while k <= hi:
        if prime(k):
            yield k
        k += M


def actual(X, M, x, divisor, second, forbidden):
    # lambda=1/divisor. The certificate itself checks all 24 actual products.
    Y = isqrt(isqrt(X))
    small = list(divisions(7*Y//10, 14*Y//10, 1, 0))
    small = [n for n in small if n not in forbidden and gcd(n,M)==1]
    left = small[:len(small)//2]
    right = small[len(small)//2:]
    if second:
        left.reverse()
        right.reverse()
    lower = X+X//(8*divisor)+1
    upper = X+X//(4*divisor)
    for p0,p1 in combinations(left, 2):
        for p2 in right:
            a = p0*p1*p2
            for p3 in small[bisect_left(small, (lower+a-1)//a):bisect_right(small,upper//a)]:
                if p3 in (p0,p1,p2) or a*p3 % M != x:
                    continue
                bottom = [p0,p1,p2,p3]
                labels = {}
                ban = forbidden.copy()
                for mask in sorted(range(1,16), key=int.bit_count):
                    subset = [bottom[j] for j in range(4) if mask>>j&1]
                    T = prod(subset)
                    if len(subset) == 1:
                        r = T
                    else:
                        lo, hi = T+1, T+T//(50*divisor)
                        r = next((v for v in divisions(lo,hi,M,T%M) if v not in ban),None)
                    if r is None or r in ban:
                        break
                    assert prime(r) and (r-T) % M == 0
                    labels[mask] = r
                    ban.add(r)
                if len(labels) == 15:
                    return labels
    raise AssertionError("no tuple")


def partitions(labels, X, M, x, D):
    rows = []
    for pi in permutations(range(4)):
        cycles = []
        seen = set()
        for j in range(4):
            if j not in seen:
                mask = 0
                while j not in seen:
                    seen.add(j)
                    mask |= 1 << j
                    j = pi[j]
                cycles.append(mask)
        n = prod(labels[mask] for mask in cycles)
        assert X < n and 2*D*(n-X) < X and n % M == x
        sign = 1 if len(cycles)%2 else -1
        divisors = []
        for k in range(len(cycles)+1):
            for S in combinations(cycles,k):
                t = prod(labels[s] for s in S)
                if t**3 <= X**2:
                    assert sum(s.bit_count() for s in S) <= 2
                    divisors.append(t)
        rows.append((n,sign,divisors,len(cycles)==1))
    return rows


def check(X,M,x,D):
    y = (2*X-x) % M
    assert gcd(x*y,M)==1
    A=actual(X,M,x,D,False,set())
    B=actual(X,M,y,D,True,set(A.values()))
    assert len(set(A.values())|set(B.values()))==30
    aa=partitions(A,X,M,x,D)
    bb=partitions(B,X,M,y,D)
    tables=[]
    for b in (1,-1):
        forward, reverse, source = Counter(), Counter(), Counter()
        total=pp=0
        for (n,s,dd,np),(m,t,ee,mp) in product(aa,bb):
            assert gcd(n,m)==1 and (n+m-2*X)%M==0
            assert 0 < D*(n+m-2*X) < X
            weight=(1-b*s*t)//2
            total+=weight
            pp+=weight*(np and mp)
            for d in dd:
                forward[m,d,n%M]+=weight
            for e in ee:
                reverse[n,e,m%M]+=weight
            source[n,m]+=weight
        assert total==288 and pp==(1-b)*18
        tables.append((forward,reverse,source,pp))
    assert tables[0][:2]==tables[1][:2]
    small=sorted({n+m-2*X for n,m in tables[0][2]})
    return dict(N=2*X, X=X, M=M, x=x, y=y, lambda_denominator=D,
                labels=[A,B], row_mass=288, pp=[t[3] for t in tables],
                forward=len(tables[0][0]), reverse=len(tables[0][1]),
                nonzero_addresses=[sum(v>0 for v in t[2].values()) for t in tables],
                shift_range=[small[0],small[-1]], shifts=len(small),
                rows=[[n,m,tables[0][2][n,m],tables[1][2][n,m]]
                      for n,m in sorted(tables[0][2])])


if __name__=="__main__":
    result=[check(10**12, 2, 1, 300),check(10**14, 30, 1, 1000)]
    Path(__file__).with_name('window_check.json').write_text(
        json.dumps(result, separators=(',',':'))+'\n')
    for sample in result:
        print({k:v for k,v in sample.items() if k not in ('rows','labels')})
