#!/usr/bin/env python3
"""R24 · 位移 N 下 LWW 结构的三项数值。内存 < 300MB。
1 分量大小：Ω∩Λ_c 的点数分布（Λ_c = {v ≡ c u mod N}）。
2 引理 A.1 的 N 倍版本：{N c/u} 与 {c/u} 的等分布对照，c ≡ -v^{-1} mod u。
3 基线：sum_p mu(N-p) / pi(N)。
"""
import json, math, sys
import numpy as np
from math import gcd

out = {}

# ---------- 1 分量 ----------
def classes(N, U0, U1, V0, V1):
    us = [u for u in range(U0, U1) if gcd(u, N) == 1]
    sizes = {}
    tot = 0
    for u in us:
        iu = pow(u, -1, N)
        v = np.arange(V0, V1, dtype=np.int64)
        v = v[np.gcd(v, u) == 1]
        c = (v * iu) % N
        tot += len(c)
        for x in c.tolist():
            sizes[x] = sizes.get(x, 0) + 1
    s = np.array(list(sizes.values()))
    mean_pt = (s.astype(float) ** 2).sum() / s.sum()      # 一个点所在分量的平均大小
    dens = (U1 - U0) * (V1 - V0) / N
    q = {}
    for k in (4, 16, 64):
        q[str(k)] = float(s[s > k * dens].sum() / s.sum())
    return dict(N=N, box=[U0, U1, V0, V1], points=int(tot), classes=int(len(s)),
                area_over_N=dens, max=int(s.max()), size_seen_by_point=mean_pt, frac_points_in_classes_above=q)

out["classes"] = [classes(N, 300, 4800, 1500, 3000) for N in (1000002, 1021020, 999958)]

# ---------- 2 A.1 的 N 倍 ----------
def equi(N, U0, U1, V0, V1, bins=20):
    h1 = np.zeros(bins); hN = np.zeros(bins); h2 = np.zeros((bins, 4)); bad = 0; n = 0
    hk = {}
    for u in range(U0, U1):
        g = gcd(u, N)
        v = np.arange(V0, V1, dtype=np.int64)
        v = v[np.gcd(v, u) == 1]
        inv = np.array([pow(int(y), -1, u) if gcd(int(y), u) == 1 else 0 for y in range(u)], dtype=np.int64)
        c = (-inv[v % u]) % u
        r1 = c / u
        rN = ((N % u) * c % u) / u
        h1 += np.histogram(r1, bins=bins, range=(0, 1))[0]
        if g == 1:
            hN += np.histogram(rN, bins=bins, range=(0, 1))[0]
            h2 += np.histogram2d(rN, (v - V0) / (V1 - V0), bins=(bins, 4), range=((0, 1), (0, 1)))[0]
            n += len(v)
        else:
            bad += len(v)
    def chi(h):
        e = h.sum() / h.size
        return float(((h - e) ** 2 / e).sum()), h.size - 1
    return dict(N=N, box=[U0, U1, V0, V1], pairs=int(n), pairs_gcd_gt1=int(bad),
                chi2_c_over_u=chi(h1), chi2_Nc_over_u=chi(hN), chi2_joint_with_v=chi(h2),
                max_rel_dev_Nc=float(np.abs(hN / hN.mean() - 1).max()))

out["equi"] = [equi(N, 200, 1400, 3000, 6000) for N in (1000000007 * 2, 223092870 * 4 + 2, 2 ** 30)]

# ---------- 3 基线 ----------
X = 4_000_000
mu = np.ones(X + 1, dtype=np.int8); isp = np.ones(X + 1, dtype=bool); isp[:2] = False
for p in range(2, X + 1):
    if isp[p]:
        isp[2 * p::p] = False
        mu[p::p] *= -1
        if p * p <= X: mu[p * p::p * p] = 0
primes = np.nonzero(isp)[0]
rows = []
for N in list(range(3_999_000, 3_999_200, 2)) + [3603600, 3063060, 2 ** 21, 2 ** 21 + 2]:
    p = primes[primes < N - 1]
    m = mu[N - p]
    rows.append((N, int(m.sum()), int(len(p)), int((m != 0).sum())))
r = np.array(rows, dtype=float)
ratio = r[:, 1] / np.sqrt(r[:, 3])
out["baseline"] = dict(count=len(rows), max_abs_sum_over_sqrt_support=float(np.abs(ratio).max()),
                       rms=float(np.sqrt((ratio ** 2).mean())), max_abs_mean=float(np.abs(r[:, 1] / r[:, 2]).max()),
                       special=[rows[-4], rows[-3], rows[-2], rows[-1]])
json.dump(out, open(sys.argv[1] if len(sys.argv) > 1 else "shift.json", "w"), indent=1)
print(json.dumps(out, indent=1))
