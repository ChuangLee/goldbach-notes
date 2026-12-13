#!/usr/bin/env python3
# N-wall reading: R_k = #{(p,p1) primes <= kN : N | p+p1} against the class-uniform prediction; split by d = (p+p1)/N. usage: nw.py N kmax
import sys, json, math
import numpy as np
N = int(eval(sys.argv[1])); K = int(sys.argv[2]); H = K * N
isp = np.ones(H + 1, dtype=bool); isp[:2] = False
for p in range(2, math.isqrt(H) + 1):
    if isp[p]: isp[p * p::p] = False
phi = N
for q in set(f for f in range(2, 2000) if N % f == 0 and all(f % g for g in range(2, int(f ** .5) + 1))): phi = phi // q * (q - 1)
out = []
k = 1
while k <= K:
    pr = np.flatnonzero(isp[:k * N + 1]); c = np.bincount(pr % N, minlength=N).astype(np.float64)
    cop = np.array([math.gcd(r, N) == 1 for r in range(N)]) if N < 3e6 else None
    R = float((c * c[(-np.arange(N)) % N]).sum()); mean = c[cop].sum() / phi
    main = phi * mean * mean; D = np.where(cop, c - mean, 0.0); cross = float((D * D[(-np.arange(N)) % N]).sum()); var = float((D * D).sum())
    out.append(dict(k=k, pairs=R, main=round(main, 1), ratio=round(R / main, 4), cross_over_main=round(cross / main, 4), var_over_main=round(var / main, 4)))
    k *= 2
print(json.dumps(dict(N=N, rows=out)))
