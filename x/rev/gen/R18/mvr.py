#!/usr/bin/env python3
# reflected Murty-Vatwani reading: T(q,a) = sum_{p<=N, p==a (q)} lambda(N-p); usage: mvr.py N
import sys, json, math
import numpy as np
N = int(eval(sys.argv[1])); r2 = math.isqrt(N)
isp = np.ones(N + 1, dtype=bool); isp[:2] = False
lam = np.ones(N + 1, dtype=np.int8)
for p in range(2, N + 1):
    if p <= r2 and isp[p]: isp[p * p::p] = False
for p in np.flatnonzero(isp):
    p = int(p); q = p
    while q <= N: lam[q::q] *= -1; q *= p
pr = np.flatnonzero(isp); pr = pr[pr < N - 1]; v = lam[N - pr].astype(np.int64)
tot = int(v.sum()); pi = len(pr); out = dict(N=N, pi=pi, total=tot, total_over_sqrt_pi=round(tot / math.sqrt(pi), 3), rows=[])
for Q in [8, 32, 128, 512, int(N ** .25), int(N ** .5)]:
    worst = 0.0; s1 = 0.0; cnt = 0
    for q in range(max(3, Q // 2), Q + 1):
        T = np.bincount(pr % q, weights=v, minlength=q); c = np.bincount(pr % q, minlength=q)
        m = c > 0; z = np.abs(T[m]) / np.sqrt(c[m]); worst = max(worst, float(z.max())); s1 += float(np.abs(T).max()); cnt += 1
    out["rows"].append(dict(Q=Q, max_z=round(worst, 2), sum_max_over_pi=round(s1 / pi, 4), moduli=cnt))
print(json.dumps(out))
