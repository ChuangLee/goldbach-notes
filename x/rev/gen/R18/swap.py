#!/usr/bin/env python3
# swap world for X16: every prime-pair slot gets the marks of a random E2E2 slot (PP -> E2E2, s fixed).
# reads E2/s^2 before/after and D_q'/D_q. usage: swap.py N [seed]
import sys, json, math
import numpy as np
N = int(eval(sys.argv[1])); rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 0)
y = N ** (1 / 3); r2 = math.isqrt(N)
lpf = np.zeros(N + 1, dtype=np.int32)
for p in range(2, r2 + 1):
    if lpf[p] == 0:
        v = lpf[p * p::p]; v[v == 0] = p; lpf[p] = p
z = lpf == 0; lpf[z] = np.arange(N + 1, dtype=np.int32)[z]
a = np.arange(3, N // 2, 2, dtype=np.int64); b = N - a
ok = (lpf[a] > y) & (lpf[b] > y); a = a[ok]; b = b[ok]; s = len(a)
ma = np.where(lpf[a] == a, 0, lpf[a]); mb = np.where(lpf[b] == b, 0, lpf[b])   # mark = small prime factor, 0 if prime
pp = (ma == 0) & (mb == 0); ee = (ma > 0) & (mb > 0)
def big(x, m):  # second factor when it is also <= sqrt N and distinct
    c = np.where(m > 0, x // np.maximum(m, 1), 0); return np.where((c <= r2) & (c != m), c, 0)
ca = big(a, ma); cb = big(b, mb)
def E2(ma, mb, ca=ca, cb=cb):
    m = np.concatenate([ma[ma > 0], mb[(mb > 0) & (mb != ma)], ca[ca > 0], cb[cb > 0]])
    q, D = np.unique(m, return_counts=True)
    return float((q * D * (D - 1.0)).sum()), dict(zip(q.tolist(), D.tolist()))
e0, D0 = E2(ma, mb)
pick = rng.choice(np.flatnonzero(ee), size=int(pp.sum()))
ma2 = ma.copy(); mb2 = mb.copy(); ma2[pp] = ma[pick]; mb2[pp] = mb[pick]; ca2 = ca.copy(); cb2 = cb.copy(); ca2[pp] = ca[pick]; cb2[pp] = cb[pick]
e1, D1 = E2(ma2, mb2, ca2, cb2)
# odd swap: PP -> P.E2, one side only
pe = (ma == 0) ^ (mb == 0); pk = rng.choice(np.flatnonzero(pe), size=int(pp.sum()))
ma3 = ma.copy(); mb3 = mb.copy(); ca3 = ca.copy(); cb3 = cb.copy(); ma3[pp] = ma[pk]; mb3[pp] = mb[pk]; ca3[pp] = ca[pk]; cb3[pp] = cb[pk]
e2, D2 = E2(ma3, mb3, ca3, cb3)
rat = np.array([D1[q] / D0[q] for q in D0])
L = sum(1 / q for q in D0)
print(json.dumps(dict(N=N, s=s, pp=int(pp.sum()), ee=int(ee.sum()), L=round(L, 4), gate=round(1 / L - math.sqrt(N) / s, 3),
    E2_real=round(e0 / s / s, 4), E2_swap=round(e1 / s / s, 4), E2_oddswap=round(e2 / s / s, 4), Dq_rise=dict(mean=round(float(rat.mean()), 3), min=round(float(rat.min()), 3), max=round(float(rat.max()), 3)))))
