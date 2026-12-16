"""R29 check: the top character of search.py agrees with lambda on small primes only.
For chi = product of Legendre symbols mod the given primes: chi(p) on the first primes, and the correlation
of lambda(y)chi(y), y=N-p, on all rows / rows whose least prime factor exceeds z."""
import sys, math, json
import numpy as np
N = int(sys.argv[1]); Q = [int(v) for v in sys.argv[2:]]
spf = np.zeros(N+1, np.int32)
for p in range(2, N+1):
    if spf[p] == 0:
        spf[p::p][spf[p::p] == 0] = p
isp = spf == np.arange(N+1); isp[:2] = False
lam = np.ones(N+1, np.int8)
for p in np.nonzero(isp)[0]:
    q = int(p)
    while q <= N:
        lam[q::q] *= -1; q *= p
def chi(v):
    r = np.ones(len(v))
    for q in Q:
        tab = -np.ones(q); tab[(np.arange(1, q)**2) % q] = 1; tab[0] = 0; r *= tab[v % q]
    return r
sm = np.array([p for p in np.nonzero(isp[:200])[0] if p > 2])
ps = np.nonzero(isp)[0]; ps = ps[(ps >= 3) & (ps <= N-3)]; y = N-ps
c = lam[y]*chi(y); out = {'N': N, 'chi': Q, 'chi_on_primes': {int(p): int(v) for p, v in zip(sm[:16], chi(sm[:16]))},
                          'minus_ones_among_first_16': int((chi(sm[:16]) == -1).sum())}
rows = []
for z in (1, 13, 50, 200, 1000):
    keep = spf[y] > z; n = int(keep.sum())
    rows.append({'least_prime_factor_above': z, 'rows': n, 'corr': round(float(c[keep].sum())/n, 4), 'z': round(float(c[keep].sum())/math.sqrt(n), 2)})
out['by_roughness'] = rows
print(json.dumps(out))
