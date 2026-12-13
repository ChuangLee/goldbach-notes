# [A] R12: 最小顶 cap*：R 档下使 min S ≤ 0 可行的最小权上限（= 杀死该世界所需的上界筛常数）。
# RUN: tools/run-limited.sh -m 3 python3 x/rev/gen/R12/cap.py <logN> -> x/rev/gen/R12/cap_<logN>.json
# (以下与 tier.py 同) X01 在逐行平方根容差（R 档：|E_d| ≤ τ·sqrt(A_d)）与 ε=c/ln N 的二进块 BV 档下的价格。
# 输出 τ*(θ1)：min S 过零的最大 τ（二分）；以及 c*(θ1)。存 τ=1、θ1=1 的极小世界与对偶读头。
# RUN: tools/run-limited.sh -m 3 python3 x/rev/gen/R12/tier.py <logN>  -> x/rev/gen/R12/tier_<logN>.json
import sys, os, json, math, numpy as np
from scipy.sparse import csr_matrix, vstack, hstack, identity
from scipy.optimize import linprog
D0 = os.path.dirname(os.path.abspath(__file__))
K = int(sys.argv[1]); N = 1 << K; cap = 1.0
mf = np.zeros(N + 1, dtype=np.int64)
for i in range(2, N + 1):
    if mf[i] == 0:
        mf[i::i] = np.where(mf[i::i] == 0, i, mf[i::i])
        if i * i > N:
            z = np.nonzero(mf[i:] == 0)[0] + i; mf[z] = z; break
def fac(v):
    f = []
    while v > 1: f.append(int(mf[v])); v //= int(mf[v])
    return f
ms = [N - p for p in range(3, N - 1) if mf[p] == p]; n = len(ms)
y = N ** .25; rt = N ** .5
cost = np.zeros(n); rough = np.zeros(n, bool); isp = np.zeros(n, bool); om = np.zeros(n, int)
rows_m = []; rows_d = []
for i, m in enumerate(ms):
    f = fac(m); isp[i] = len(f) == 1; om[i] = len(f)
    if f[0] > y:
        rough[i] = True; cost[i] = 1 - sum(1 for q in f if q <= rt) + 2 * (len(f) == 3)
    ds = {1}
    for q in f: ds |= {d * q for d in ds}
    for d in ds: rows_m.append(i); rows_d.append(d)
rows_m = np.array(rows_m); rows_d = np.array(rows_d); Mreal = int(rough.sum())
cache = {}
def mats(th1):
    if th1 not in cache:
        sel = rows_d <= N ** th1 + 1e-9
        dd, inv = np.unique(rows_d[sel], return_inverse=True); R = len(dd)
        A = csr_matrix((np.ones(sel.sum()), (inv, rows_m[sel])), shape=(R, n)); Ad = np.asarray(A.sum(1)).ravel()
        cache[th1] = (dd, A, Ad)
    return cache[th1]
def solve(th1, mode, par, keep=False, cap=1.0):
    dd, A, Ad = mats(th1); R = len(dd); I = identity(R, format="csr")
    Aub = [hstack([A, -I]), hstack([-A, -I])]; bub = [Ad, -Ad]
    if mode == "R": eb = [(0, par * math.sqrt(a)) for a in Ad]
    else:
        blk = np.floor(np.log2(dd)).astype(int); nb = blk.max() + 1
        Bm = csr_matrix((np.ones(R), (blk, np.arange(R))), shape=(nb, R))
        Aub.append(hstack([csr_matrix((nb, n)), Bm])); bub.append(par / math.log(N) * (Bm @ Ad)); eb = [(0, None)] * R
    r = linprog(np.concatenate([cost, np.zeros(R)]), A_ub=vstack(Aub, format="csr"), b_ub=np.concatenate(bub), bounds=[(0, 1 + cap)] * n + eb, method="highs")
    if r.status != 0: return None
    w = r.x[:n]; o = dict(val=float(r.fun) / Mreal, M_w=float(w[rough].sum()) / Mreal, P_w=float(w[rough & isp].sum()) / Mreal, mass=float(w.sum()) / n)
    if keep:
        mg = r.ineqlin.marginals; o["_w"] = w; o["_lam"] = {int(d): float(mg[R + j] - mg[j]) for j, d in enumerate(dd) if abs(mg[R + j] - mg[j]) > 1e-9}
    return o
def crit(th1, mode, lo, hi):
    if solve(th1, mode, lo)["val"] <= 0: return 0.0
    if solve(th1, mode, hi)["val"] > 0: return hi
    for _ in range(9):
        mid = (lo + hi) / 2
        if solve(th1, mode, mid)["val"] > 0: lo = mid
        else: hi = mid
    return (lo + hi) / 2
out = dict(N=N, M=Mreal, cap_star={})
for th, tau in [(1.0, 1.0), (1.0, 2.0), (0.75, 1.0), (0.5, 1.0), (1.0, 0.75)]:
    lo, hi = 0.0, 1.0
    if solve(th, "R", tau, cap=hi)["val"] > 0: out["cap_star"]["%s|%s" % (th, tau)] = ">1"; continue
    for _ in range(9):
        mid = (lo + hi) / 2
        if solve(th, "R", tau, cap=mid)["val"] > 0: lo = mid
        else: hi = mid
    out["cap_star"]["%s|%s" % (th, tau)] = round(1 + (lo + hi) / 2, 3); print(th, tau, out["cap_star"]["%s|%s" % (th, tau)], flush=True)
json.dump(out, open(os.path.join(D0, "cap_%d.json" % K), "w"), indent=0)
