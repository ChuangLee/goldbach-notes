"""X39. Two composite summands, a one-sided test, and an exact collision.
Run with Python 3 and NumPy. Writes JSON to stdout. Does not read graph caches.
"""
from pathlib import Path
from math import isqrt, log, fsum
import json
import numpy as np

D = Path(__file__).resolve().parent
PLAN = json.loads((D / 'plan.json').read_text())


def cutoffs(n):
    r = int(n**0.4)
    assert r**5 <= n*n < (r+1)**5
    return [r, isqrt(n)//2]


def sieve(limit):
    # Total number of factors with multiplicity. Counts prime squares as E2.
    omega = np.zeros(limit+1, dtype=np.int8)
    for p in range(2, limit+1):
        if omega[p] == 0:
            q = p
            while q <= limit:
                omega[q::q] += 1
                q *= p
    mu = np.where(omega % 2, -1, 1)
    for p in range(2, isqrt(limit)+1):
        if omega[p] == 1:
            mu[p*p::p*p] = 0
    return omega, mu


def short(n, r, mu):
    a = np.full(n+1, log(r))
    rough = np.ones(n+1, dtype=bool)
    for d in range(2, r+1):
        rough[d::d] = False
        if mu[d]:
            a[d::d] += mu[d]*log(r/d)
    return a, rough


def row(a, omega, lo, hi, r):
    # Ordered pair array, endpoints are repeated only by reflection.
    c = log(r)
    x, y = a[lo:hi], a[lo:hi][::-1]
    k = omega[lo:hi]
    p = k == 1
    b = np.where(p, 0., x)
    f = b * b[::-1]
    two = k == 2
    assert np.all(b[two] >= -1.e-9)
    s22 = f[two & two[::-1]].sum()
    loss = -f[f < 0].sum()
    lower = s22 - loss
    aa = (x*y).sum()
    ap = c*y[p].sum()
    threshold = aa - 2*ap
    # This is the first joint prime read. Neither the lower bound nor the
    # threshold above uses a count of simultaneous prime hits as input.
    hits = int(np.count_nonzero(p & p[::-1]))
    actual = f.sum()
    assert abs(actual - threshold - hits*c*c) < 1.e-7*len(x)
    assert lower <= actual + 1.e-7*len(x)
    assert lower <= threshold + 1.e-7*len(x) or hits > 0
    metrics = dict(AA=aa, AP=ap, threshold=threshold, C22=s22,
                   opposite=loss, omitted=actual-lower, Cboth=actual,
                   margin=lower-threshold, full_margin=actual-threshold)
    return dict(pairs=hits, per_site={k: round(float(v)/len(x), 10)
                                      for k,v in metrics.items()})


def pair_collision(n, lo, a, omega, rough, r, reference):
    # Keep all single-site divisor flags through r, all A-values and both
    # mixed sums. This relabelling is a synthetic assignment, not factoring
    # a different integer. Each position changes its reflected mate too.
    x = np.arange(lo, n//2)
    x = x[rough[x] & rough[n-x]]
    pp = x[(omega[x] == 1) & (omega[n-x] == 1)]
    cc = x[(omega[x] == 2) & (omega[n-x] == 2)]
    for res in sorted(set(pp%30) & set(cc%30)):
        i, j = int(pp[pp%30 == res][0]), int(cc[cc%30 == res][0])
        idx = [i, j, n-i, n-j]
        assert all(not any(t%d == 0 for d in range(2,r+1)) for t in idx)
        assert all(a[t] == log(r) for t in idx)
        perm = omega.copy()
        perm[n-i],perm[n-j] = omega[n-j],omega[n-i]
        changed = row(a, perm, lo, n-lo+1, r)
        assert changed['pairs'] == reference['pairs']-2
        for key in ('AA','AP','threshold'):
            assert abs(changed['per_site'][key]-reference['per_site'][key]) < 1.e-8
        return dict(old_edges=[[i,n-i],[j,n-j]], exchange=[n-i,n-j],
                    ordered_prime_change=-2, signed_change_over_logR2=-2,
                    margin_after=changed['per_site']['margin'])
    return None


def run(n,r,omega,mu):
    lo = n//4+1
    hi = n-lo+1
    a, rough = short(n,r,mu)
    real = row(a,omega,lo,hi,r)
    swap = pair_collision(n,lo,a,omega,rough,r,real)
    # Ordinary null retains divisibility by 2, 3 and 5 and the full record
    # multiset in every upper mod-30 class. The midpoint never moves.
    u, b = omega.copy(), a.copy()
    for start in range(n//2+1,n//2+31):
        z = slice(start,hi,30)
        b[z] = np.roll(a[z],1)
        u[z] = np.roll(omega[z],1)
    rotated = row(b,u,lo,hi,r)
    return dict(N=n,R=r,sites=hi-lo,real=real,rotated=rotated,swap=swap)


def small_check(omega,mu):
    # Independent factorization and direct log sums, including prime powers.
    for r in [2,3,5,13,31]:
        a,rough = short(4096,r,mu)
        for x in range(2,4097):
            t, factors = x, []
            for p in range(2,isqrt(x)+1):
                while t%p == 0:
                    factors.append(p)
                    t //= p
            if t>1:
                factors.append(t)
            terms = [(1,1)]
            for p in sorted(set(factors)):
                terms += [(d*p,-s) for d,s in terms if d*p<=r]
            assert omega[x] == len(factors) and rough[x] == (min(factors)>r)
            assert abs(a[x]-fsum(s*log(r/d) for d,s in terms)) < 1.e-12
    # With no opposite-sign debit the lower-bound inequality need not hold.
    for n in range(64,4097,2):
        r = isqrt(n)//2
        a,_ = short(n,r,mu)
        out = row(a,omega,n//4+1,n-n//4,r)['per_site']
        if out['C22'] > out['Cboth']+1.e-6:
            return [n,r,out['C22'],out['Cboth']]
    # Retain the unsuccessful whole-window search. A single negative
    # summand refutes only the pointwise inequality.
    for n in range(64,4097,2):
        r = isqrt(n)//2
        a,_ = short(n,r,mu)
        for i in range(n//4+1,n//2):
            j=n-i
            if 1 < omega[i] and 1 < omega[j] and a[i]*a[j] < -1.e-6:
                return dict(no_window_failure_through=4096, edge=[i,j], R=r,
                            weights=[round(float(a[t]),10) for t in (i,j)])
    raise AssertionError('no negative edge')


if __name__ == '__main__':
    assert __debug__
    omega,mu=sieve(max(PLAN['reference']+PLAN['transfer']))
    result={'drop_debit_check':small_check(omega,mu)}
    for stage in ['reference','transfer']:
        result[stage]=[run(n,r,omega,mu) for n in PLAN[stage] for r in cutoffs(n)]
    print(json.dumps(result,ensure_ascii=False,indent=1))
