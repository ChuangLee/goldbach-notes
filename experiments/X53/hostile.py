"""Cross-check X53 isolated-hole gauges.  Run with /usr/bin/python3 -B hostile.py.
Only stdout is written.  Fixed seeds, all sums M<=2*N, every product ab<=2*N.
"""
import json
import math
import random
import sys
import numpy as np


def scalar(x):
    return round(float(x), 7)


def primes(x):
    prime = np.ones(x+1, dtype=bool)
    prime[:2] = False
    for d in range(2, math.isqrt(x)+1):
        if prime[d]:
            prime[d*d::d] = False
    return prime


def convolution(a, b, x):
    size = 1 << (len(a) + len(b) - 2).bit_length()
    result = np.fft.irfft(np.fft.rfft(a, size)*np.fft.rfft(b, size), size)
    return result[:x+1].copy()


def gcd_reuse(n, prime):
    """All 0<h<=N even. Compute sum_{d|h} mu(d) * count of p with d|N-p."""
    p = np.flatnonzero(prime[:(2*n)//5+1])
    p = p[p*5 > n]
    flags = np.zeros(n+1, dtype=np.int64)
    flags[n-p] = 1
    # Two divisor transforms by prime-power recursion.  First compute
    # counts[d] = sum_{d|m} flags[m].  Then compute mobius on all d.
    counts = flags.copy()
    mu = np.ones(n+1, dtype=np.int32)
    for r0 in np.flatnonzero(prime[:n+1]):
        r = int(r0)
        if r*r<=n:
            # The contribution from powers r^j must use counts from before r.
            powers = []
            j = r
            while j<=n:
                powers.append(counts[j::j].copy())
                j *= r
            for part in powers:
                counts[1:len(part)+1] += part
            mu[r*r::r*r] = 0
        else:
            counts[1:n//r+1] += counts[r::r]
        mu[r::r] *= -1
    assert counts[1] == len(p)
    survive = counts*mu
    # zeta transform in the opposite direction
    for r0 in np.flatnonzero(prime[:n+1]):
        r = int(r0)
        old = survive[1:n//r+1].copy()
        j = r
        while j<=n:
            survive[j::j] += old[:n//j]
            j *= r
    h = 2+2*int(np.argmin(survive[2::2]))
    audit = []
    for k in sorted({2,6,30,210,2310,h,n}):
        if k>n:
            continue
        direct = np.gcd(n-p,k) == 1
        assert int(direct.sum())==int(survive[k])
        rem = k
        pred = float(len(p))
        for r in range(2,math.isqrt(k)+1):
            if rem%r:
                continue
            if n%r:
                pred *= (r-2)/(r-1)
            while rem%r==0:
                rem //= r
        if rem>1 and n%rem:
            pred *= (rem-2)/(rem-1)
        after_shift = int(np.count_nonzero(direct & ~prime[np.maximum(0,p-k)]))
        audit.append([k, int(survive[k]), scalar(pred), after_shift])
    # Small direct sample against the global transforms
    rng = random.Random(n)
    for k in [rng.randint(1,n) for _ in range(47)]:
        assert counts[k]==np.count_nonzero((n-p)%k==0)
        assert survive[k]==np.count_nonzero(np.gcd(n-p,k)==1)
    return dict(primes=int(len(p)), range="N/5 < p <= 2N/5", even_shifts=n//2,
                least_h_at_min=h, min_remaining=int(survive[h]),
                audit_h_left_expected_without_shifted_prime=audit)


def measure_dirichlet(n, f, a, b, carrier):
    """Direct hyperbola sum and independent grouping by product n."""
    x = 2*n
    indices = np.arange(1,x+1)
    Ab = np.cumsum(b)[x//indices]
    fAb = np.cumsum(f*b)[x//indices]
    first = np.dot(a[1:]*(f[1:]-1), Ab)
    both = np.dot(a[1:], f[1:]*fAb-Ab)
    whole = np.zeros(x+1)
    slot = np.zeros(x+1)
    checked = 0
    for d in range(1, math.isqrt(x)+1):
        dest = slice(d*d,x+1,d)
        z = slice(d,x//d+1)
        assert np.array_equal(f[dest],f[d]*f[z])
        left = a[d]*b[z]
        right = b[d]*a[z]
        right[0] = 0
        whole[dest] += left+right
        slot[dest] += carrier[d]*left+carrier[z]*right
        checked += len(left)
    err1 = abs(np.dot(slot[1:],f[1:]-1)-first)
    err2 = abs(np.dot(whole[1:],f[1:]-1)-both)
    assert max(err1,err2)<1e-6
    return dict(unordered_products_checked=checked, first_twisted=scalar(first),
                both_twisted=scalar(both), recompiled_error=scalar(max(err1,err2)))


def one_mode(n,prime,ordered,mode,frozen):
    x = 2*n
    T = n**(.5 if mode=="root" else 4/7)
    seed = 5300003 + n
    rng = random.Random(seed)
    f = np.ones(x+1)
    carrier = np.zeros(x+1, dtype=bool)
    fixed = random_pairs = large_kept = 0
    variance_small = variance_big = 0.
    for v in ordered:
        p = int(v)
        q = n-p
        if p>q:
            continue
        if p<=2*T or p==q:
            labels = [(q,0.)]
            fixed += 1
        else:
            delta = p/n if mode=="root" else 0.5*(2*p/n)**(2/3)
            choose_q = rng.random() < delta
            labels = [(p,0. if choose_q else 1/(1-delta)),(q,1/delta if choose_q else 0.)]
            large_kept += int(choose_q)
            random_pairs += 1
            variance_small += delta*(n/p)**2
            variance_big += delta**-(1 if mode=="root" else 2)
        for r,w in labels:
            assert r*r>x
            assert not np.any(carrier[r::r])
            carrier[r::r] = True
            f[r::r] = w
    assert np.all(f[ordered]*f[n-ordered]==0)
    assert np.all(f[2*ordered]*f[2*(n-ordered)]==0)
    assert f[1]==1 and f.min()>=0
    ones, sign_a, sign_b = frozen
    dirichlet = measure_dirichlet(n,f,sign_a,sign_b,carrier)
    def prefix(z):
        return scalar(np.max(np.abs(np.cumsum((f-1)*z))))
    linear = {label:prefix(z) for label,z in zip(("all","primes","sign_a","sign_b"),(ones,prime,sign_a,sign_b))}
    # All residue sums through 64, every prefix along each residue
    best=0.
    for d in range(1,65):
        for r in range(d):
            best=max(best,float(np.max(np.abs(np.cumsum(f[r::d]-1)))))
    linear["residue_prefix_64"]=scalar(best)
    tables = {}
    composite = ones-prime
    composite[1] = 0
    limit = 3*n//2
    for name,a,b in [("all",ones,ones),("prime_prime",prime,prime),("prime_composite",prime,composite),
                     ("signed",sign_a,sign_b)]:
        raw = convolution(f*a,f*b,x)-convolution(a,b,x)
        corrections = []
        for d in (1,2):
            m = d*n
            c = float(np.sum(a[d*ordered]*b[d*(n-ordered)]))
            corrections.append([m, scalar(raw[m]), scalar(c)])
            raw[m]+=c
        low = 2+int(np.argmax(np.abs(raw[2:limit+1])))
        high = limit+1+int(np.argmax(np.abs(raw[limit+1:])))
        direct_error = 0.
        for m in sorted({2,n-2,n,n+2,limit,2*n-1,2*n,low,high}):
            idx = np.arange(1,m)
            z = float(np.dot(a[idx]*b[m-idx],f[idx]*f[m-idx]-1))
            if m in (n,2*n):
                z+=corrections[m//n-1][2]
            direct_error=max(direct_error,abs(z-raw[m]))
        assert direct_error<1e-6
        tables[name]=dict(max_inside=[low,scalar(abs(raw[low]))],
                          max_tail=[high,scalar(abs(raw[high]))],
                          raw_and_correction=corrections, direct_error=scalar(direct_error))
    return dict(mode=mode, seed=seed,T=scalar(T),fix_q=fixed,random_pairs=random_pairs,keep_q=large_kept,
                peak=scalar(f.max()),variance_scale=[scalar(variance_small),scalar(variance_big)],
                linear=linear, dirichlet=dirichlet, additive=tables)


def run(n):
    assert n>=1000 and n%2==0
    prime=primes(2*n)
    ordered = np.flatnonzero(prime[:n+1]&prime[n::-1])
    frozen = [np.ones(2*n+1)]
    labels=np.random.default_rng(2097152+n)
    for _ in range(2):
        frozen.append(labels.choice([-1.,1.],2*n+1))
    for z in frozen:
        z[0]=0.
    return dict(N=n,ordered_prime_pairs=len(ordered),gcd=gcd_reuse(n,prime),
                checks=[one_mode(n,prime,ordered,mode,frozen) for mode in ("root","full")])


if __name__=="__main__":
    cases=[int(z) for z in sys.argv[1:]] or [65536,110332,210210,524288]
    print(json.dumps([run(n) for n in cases], indent=1))
