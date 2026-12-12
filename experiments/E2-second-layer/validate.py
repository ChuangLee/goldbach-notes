"""Independent sieve, direct spot checks, global pair totals and mod-3 checks."""
from math import isqrt
import json
from pathlib import Path
import numpy as np
from analyze import HERE, STOP, X, load


def main():
    prime = np.ones(X+1, dtype=bool)
    prime[:2] = False
    for p in range(2,isqrt(X)+1):
        if prime[p]:
            prime[p*p::p] = False
    primes = np.flatnonzero(prime)
    squares = []
    powers = []
    for q in primes[primes<=isqrt(X)]:
        v,k = int(q)**2,2
        while v<=X-2:
            powers.append((v,k))
            if k==2:
                squares.append(v)
            v *= int(q)
            k += 1
    u = load('T.u16','<u2')
    w = load('Tprime.f64','<f8')
    rng = np.random.default_rng(20261208)
    points = np.unique(np.r_[np.arange(5001),rng.integers(0,STOP,1024),STOP-1])
    v,ks = np.array(powers).T
    sq = np.array(squares)
    worst = 0.
    for i in points:
        n = 2*i
        usable = sq[sq<=n]
        assert u[i] == np.count_nonzero(prime[n-usable])
        keep = v<=n
        direct = np.sum(prime[n-v[keep]]/ks[keep])
        worst = max(worst,abs(direct-w[i]))
    assert worst<1e-10
    # Sum over prime powers first, counting complementary primes by binary search.
    totals = np.where(v%2, np.searchsorted(primes,X-v,side='right')-1, 1)
    assert int(u.sum(dtype=np.uint64)) == int(totals[ks==2].sum())
    assert abs(w.sum()-np.sum(totals/ks)) < 1e-4
    # N=1 mod 3: either q=3 or p=3, with disjoint representations.
    ns = 2*np.arange(2,STOP,3)
    expect = np.zeros(len(ns),dtype=np.uint8)
    keep = ns>=9
    expect[keep] = prime[ns[keep]-9]
    exceptions = sq+3
    exceptions = exceptions[(exceptions%6==4)&(exceptions<=X)]
    expect[(exceptions-4)//6] += 1
    assert np.array_equal(u[2::3],expect)
    data = dict(primes=len(primes), bases=len(sq), powers=len(v), check_points=len(points),
                max_weighted_error=float(worst), sum_T=int(totals[ks==2].sum()),
                max_T=int(u.max()), sum_Tprime=float(np.sum(totals/ks)),
                mod3_checked=len(ns), mod3_1_max=int(expect.max()))
    (HERE/'validation.json').write_text(json.dumps(data,indent=2)+'\n')
    print(data)


if __name__ == '__main__':
    main()
