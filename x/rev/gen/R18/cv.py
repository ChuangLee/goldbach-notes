#!/usr/bin/env python3
# X16 CVsize real readings. pool: 3<=a<b odd, a+b=N, lpf(a),lpf(b)>y=N^(1/3). marks q prime in (y, sqrt N], q | ab.
# usage: cv.py N [N...]  -> JSON lines
import sys, json, math
import numpy as np
def run(N):
    y = N ** (1 / 3); r2 = math.isqrt(N)
    lpf = np.zeros(N + 1, dtype=np.int32)
    for p in range(2, r2 + 1):
        if lpf[p] == 0:
            v = lpf[p * p::p]; v[v == 0] = p
            lpf[p] = p
    lpf[lpf == 0] = np.arange(N + 1, dtype=np.int32)[lpf == 0]
    a = np.arange(3, N // 2, 2, dtype=np.int64); b = N - a
    ok = (lpf[a] > y) & (lpf[b] > y)
    a = a[ok]; b = b[ok]; s = len(a)
    pa = lpf[a] == a; pb = lpf[b] == b
    r = int((pa & pb).sum())
    qs = [q for q in range(int(y) + 1, r2 + 1) if lpf[q] == q and q > y]
    L = sum(1 / q for q in qs); E2 = 0.0; top = []; Dm = 0.0; R = 1 + math.log(2)
    for q in qs:
        D = int(((a % q == 0) | (b % q == 0)).sum())
        E2 += q * D * (D - 1)
        t = math.log(q) / math.log(N)
        model = 2 * s / (q * (1 - t) * R)
        top.append((D / model if model else 0, q, D))
    ratios = np.array([x[0] for x in top])
    return dict(N=N, y=round(y, 2), s=s, s_over_3sqrtN=round(s / (3 * math.sqrt(N)), 3), r=r, r_over_s=round(r / s, 4),
                L=round(L, 4), E2_over_s2=round(E2 / s / s, 4), E2_over_c2=round(E2 / (s - r) ** 2, 4),
                cauchy_lhs_c2=round((s - r) ** 2 / s ** 2, 4), cauchy_rhs=round(L * (E2 + math.sqrt(N) * (s - r)) / s ** 2, 4),
                Dq_over_model=dict(mean=round(float(ratios.mean()), 3), min=round(float(ratios.min()), 3), max=round(float(ratios.max()), 3)),
                nq=len(qs))
for x in sys.argv[1:]:
    print(json.dumps(run(int(eval(x)))), flush=True)
