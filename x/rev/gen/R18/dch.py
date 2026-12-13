#!/usr/bin/env python3
# bilinear reflected Chowla: rows l_m(k) = lambda(N - m k), k <= X = N/M, m <= M coprime to N.
# Gram off-diagonal sum_k lambda(N-mk) lambda(N-m'k) against 0; also mixed rows Lambda(N-mk) x lambda(N-m'k). usage: dch.py N M
import sys, json, math
import numpy as np
N = int(eval(sys.argv[1])); M = int(sys.argv[2]); X = N // M; r2 = math.isqrt(N)
isp = np.ones(N + 1, dtype=bool); isp[:2] = False
for p in range(2, r2 + 1):
    if isp[p]: isp[p * p::p] = False
lam = np.ones(N + 1, dtype=np.int8)
for p in np.flatnonzero(isp):
    p = int(p); q = p
    while q <= N: lam[q::q] *= -1; q *= p
ms = [m for m in range(1, M + 1) if math.gcd(m, N) == 1]; k = np.arange(1, X + 1, dtype=np.int64)
Lm = np.array([lam[N - m * k] for m in ms], dtype=np.float64); Pm = np.array([isp[N - m * k] * math.log(N) for m in ms], dtype=np.float64)
off = ~np.eye(len(ms), dtype=bool)
G = Lm @ Lm.T; H = Pm @ Lm.T
print(json.dumps(dict(N=N, M=M, rows=len(ms), X=X, noise=round(1 / math.sqrt(X), 5),
    lamlam=dict(rms=round(float(np.sqrt((G[off] ** 2).mean()) / X), 5), max=round(float(np.abs(G[off]).max() / X), 5), top_eig_over_X=round(float(np.linalg.eigvalsh(np.where(off, G, 0)).max() / X), 4)),
    Lamlam=dict(rms=round(float(np.sqrt((H ** 2).mean()) / X), 5), max=round(float(np.abs(H).max() / X), 5), op_over_X=round(float(np.linalg.norm(H, 2) / X), 4), noise=round(math.sqrt(math.log(N) / X), 5)))))
