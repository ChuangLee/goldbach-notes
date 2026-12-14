"""Choose the cube using X26's frozen table, before examining any reflected primes."""
from itertools import combinations, product
from math import isqrt, prod
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OLD = json.loads((HERE.parent/'X26/readout.json').read_text())['programs'][-1]
TABLE = OLD['signatures']['1']
MOD = TABLE['m']
ONES = frozenset(TABLE['g'])
assert MOD==515


def g(t):
    return int(t%MOD in ONES)


def primes(n):
    v = bytearray(b'\1')*(n+1)
    for p in range(2,isqrt(n)+1):
        if v[p]:
            v[p*p::p] = bytes((n-p*p)//p+1)
    return [k for k in range(2,n+1) if v[k]]


def shape(b, pairs):
    rows = sorted((33*b*x*y*z,g(b*x)^g(y*z)) for x,y,z in product(*pairs))
    # Both translates lie in the same middle window.
    lo = 4*rows[-1][0]//3+1
    lo += lo%2
    hi = 3*rows[0][0]//2-2
    hi -= hi%2
    if hi-lo<10**9:
        return
    for x,y,z in product(*pairs):
        if (x*y*z)**2<=hi+2:
            return
        for d,e in [(b*x,y*z),(b*y,x*z),(b*z,x*y)]:
            if max(11*d,e)**2>lo or (3*e)**2<=hi+2:
                return
    return dict(b=b,pairs=pairs,lo=lo,hi=hi,rows=rows)


def cubes(limit=5000):
    ps = primes(limit)
    for b in ps:
        if b<=11:
            continue
        if 6*b>limit:
            break
        # A bit at the B-side must be invariant under all three choices.
        pool = [p for p in ps if 5*b<p<15*b and g(b*p)==g(3*b*p)==g(11*b*p)]
        high = [p for p in pool if g(b*p)]
        low = [p for p in pool if not g(b*p)]
        for c in (0,1):
            # For distinct axes the required matrix is an XOR checkerboard.
            join = {p:{q for q in low if g(p*q)!=c} for p in high}
            for h in combinations(high,3):
                if any(g(p*q)!=c for p,q in combinations(h,2)):
                    continue
                bins = []
                for i,p in enumerate(h):
                    x,y = h[i-2],h[i-1]
                    bins.append(sorted(q for q in join[x]&join[y] if 9*min(p,q)>8*max(p,q)))
                for t in product(*bins):
                    a = list(zip(t,h))
                    if any(max(x)>=min(y) for x,y in zip(a,a[1:])):
                        continue
                    if any(g(p*q)!=c for p,q in combinations(t,2)):
                        continue
                    s = shape(b,a)
                    if s:
                        yield s


def choose():
    for idx,s in enumerate(cubes(),1):
        # Joint local admissibility for BOTH shifts, without using any large primes.
        counts = {p:p-len({(v-h)%p for v,_ in s['rows'] for h in (0,2)})
                  for p in primes(17)}
        if min(counts.values())>0:
            return dict(s,index=idx,allowed=counts,modulus=MOD)
    raise ValueError('no jointly admissible cube in the declared box')


if __name__=='__main__':
    print(json.dumps(choose(),separators=(',',':')))
