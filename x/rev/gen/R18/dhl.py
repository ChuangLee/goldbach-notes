#!/usr/bin/env python3
# reflected Type-II rows: v_m(n) = Lambda(N - m n), n <= X = N/M, m <= M.
# Gram G(m,m') = sum_n v_m v_m' against the dilated Hardy-Littlewood prediction S(m,m') X.
# worlds: real ; parity (weight Lambda(N-mn)(1+lambda(mn)), no prime pair survives, Type-I unchanged in mean)
# usage: dhl.py N M  -> one JSON line
import sys, json, math
import numpy as np
N = int(eval(sys.argv[1])); M = int(sys.argv[2]); X = N // M
r2 = math.isqrt(N)
isp = np.ones(N + 1, dtype=bool); isp[:2] = False
for p in range(2, r2 + 1):
    if isp[p]: isp[p * p::p] = False
small = [p for p in range(2, 2000) if isp[p]]
lam = np.ones(max(X, M) + 1, dtype=np.int8)          # Liouville up to X
for p in range(2, len(lam)):
    if isp[p]:
        q = p
        while q < len(lam): lam[q::q] *= -1; q *= p
ms = [m for m in range(1, M + 1) if math.gcd(m, N) == 1]
n = np.arange(1, X + 1, dtype=np.int64)
V = np.zeros((len(ms), X), dtype=np.float32)
for i, m in enumerate(ms):
    k = N - m * n; V[i] = np.where(isp[k], np.log(np.maximum(k, 2)), 0.0)
def S(m, m2):
    s = 1.0
    for l in small:
        bad = set()
        for mm in (m, m2):
            if mm % l: bad.add((N * pow(mm, -1, l)) % l)
            elif N % l == 0: return 0.0
        s *= (1 - len(bad) / l) / (1 - 1 / l) ** 2
    return s
P = np.array([[S(a, b) for b in ms] for a in ms]) * X
def read(V):
    G = (V.astype(np.float64) @ V.astype(np.float64).T)
    off = ~np.eye(len(ms), dtype=bool)
    E = np.where(off, G - P, 0.0); Poff = np.where(off, P, 0.0)
    rel = (G[off] / P[off] - 1)
    return dict(op_err_over_op_pred=round(float(np.linalg.norm(E, 2) / np.linalg.norm(Poff, 2)), 5),
                top_eig_err_over_trace=round(float(np.linalg.eigvalsh(E).max() / np.trace(G)), 5),
                rel_mean=round(float(rel.mean()), 5), rel_rms=round(float(np.sqrt((rel ** 2).mean())), 5))
out = dict(N=N, M=M, rows=len(ms), X=X, sqrtX_scale=round(math.log(N) / math.sqrt(X), 5), real=read(V))
Vf = V * (1 + np.outer(lam[ms], lam[1:X + 1])).astype(np.float32)
out["parity"] = read(Vf)
print(json.dumps(out))
