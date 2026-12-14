"""Sieve the frozen array along even shifts. Search uses probable-prime filters.
The verifier recomputes all divisibility and primality decisions by trial division.
"""
import json
from math import isqrt
from cube import HERE, primes


def passes(n):
    k = n-1
    while k%2==0:
        k //= 2
    for a in (2,3,5,7,11,13,17):
        t = pow(a,k,n)
        if t==1:
            continue
        j = k
        while t!=n-1:
            if j==n-1:
                return False
            t = t*t%n
            j *= 2
    return True


def scan(s, rough=37):
    lo,hi = s['lo'],s['hi']
    targets = [n-2*c for n,c in s['rows']]
    full = [n-h for n,_ in s['rows'] for h in (0,2)]
    wheel,period = [0],1
    for p in primes(17):
        forbidden = {t%p for t in full}
        wheel = [v for u in wheel for v in range(u,period*p,period) if v%p not in forbidden]
        period *= p
    ps = primes(5000)
    coeff = [(p,pow(period,-1,p)) for p in ps if p>17]
    seen = 0
    for i,r in enumerate(sorted(wheel)):
        start = lo+(r-lo)%period
        size = (hi-start)//period+1
        good = bytearray(b'\1')*size
        for p,a in coeff:
            for j in {(t-start)*a%p for t in (full if p<=rough else targets)}:
                good[j::p] = bytes((size-1-j)//p+1)
        j = good.find(1)
        while j!=-1:
            N = start+j*period
            seen += 1
            if (isqrt(N)==isqrt(N+2) and all(passes(N-t) for t in targets)
                    and all(not passes(N+2*(1-c)-n) for n,c in s['rows'])):
                return dict(N=N,wheel=period,residue=r,bucket=i,seen=seen,rough=rough)
            j = good.find(1,j+1)
    raise RuntimeError('no hit')


if __name__=='__main__':
    print(json.dumps(scan(json.loads((HERE/'frozen.json').read_text())),separators=(',',':')))
