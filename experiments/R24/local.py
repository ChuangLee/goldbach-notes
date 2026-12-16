#!/usr/bin/env python3
"""R24 · sum_p mu(N-p) 的有限尺度主项：与 N 互素的 n<N 上，按 N-p 的局部频率加权的 mu 均值。
权 w(n) = prod_{q|n, q>2} (q-1)/(q-2)，n 与 N 互素。内存 < 200MB。"""
import json, sys
import numpy as np
from math import gcd
X = 4_000_000
mu = np.ones(X + 1, dtype=np.int8); isp = np.ones(X + 1, dtype=bool); isp[:2] = False
w = np.ones(X + 1, dtype=np.float64)
for p in range(2, X + 1):
    if isp[p]:
        isp[2 * p::p] = False
        mu[p::p] *= -1
        if p > 2: w[p::p] *= (p - 1) / (p - 2)
        if p * p <= X: mu[p * p::p * p] = 0
primes = np.nonzero(isp)[0]
rows = []
for N in [3603600, 3063060, 2 ** 21, 2 ** 21 + 2, 3999998, 3999996, 3423420, 2042040]:
    p = primes[primes < N - 1]; p = p[N % p != 0]
    obs = mu[N - p].sum() / len(p)
    n = np.arange(1, N)
    cop = np.gcd(n, N) == 1
    m1 = mu[1:N][cop].sum() / cop.sum()
    m2 = (mu[1:N][cop] * w[1:N][cop]).sum() / w[1:N][cop].sum()
    rows.append(dict(N=N, pi=int(len(p)), observed=float(obs), plain_coprime_mean=float(m1), weighted_coprime_mean=float(m2),
                     sigma=float(1 / np.sqrt(len(p)))))
json.dump(rows, open(sys.argv[1], "w"), indent=1)
for r in rows: print(r)
