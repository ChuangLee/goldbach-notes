# [A] R12: X01 的 I 型价格曲线。世界 w(m)∈[0,1+c]，m=N-p；数据 = 对每个 d≤N^θ1 的行和，按二进块 BV 容差 ε。
#   目标 min S = Σ w(m)·c(m)，c = 1_rough·(1 − mid + 2·t_θ)；同时存极小世界与对偶权（最优的线性整除表读头）。
# 预言（跑前写下）[灵感]：ε=.1 不过零；ε=.03 的过零点 θ1*≥.9；ε=0 的过零点在 (.75,1)。
# RUN: tools/run-limited.sh -m 3 python3 x/rev/gen/R12/price.py <logN> [cap]  -> x/rev/gen/R12/price_<logN>_<cap>.json
import sys, os, json, math, numpy as np
from scipy.sparse import csr_matrix, vstack, hstack, identity
from scipy.optimize import linprog
D0 = os.path.dirname(os.path.abspath(__file__))
K = int(sys.argv[1]); N = 1 << K; cap = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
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
cost = np.zeros(n); costMD = np.zeros(n); rough = np.zeros(n, bool); isp = np.zeros(n, bool)
rows_m = []; rows_d = []
for i, m in enumerate(ms):
    f = fac(m); isp[i] = len(f) == 1
    if f[0] > y:
        rough[i] = True; mid = sum(1 for q in f if q <= rt)
        t = 1 if len(f) == 3 else 0          # θ=2/3: 全部三因子登记
        costMD[i] = 1 - mid; cost[i] = 1 - mid + 2 * t
    ds = {1}
    for q in f: ds |= {d * q for d in ds}
    for d in ds:
        rows_m.append(i); rows_d.append(d)
rows_m = np.array(rows_m); rows_d = np.array(rows_d)
Mreal = int(rough.sum()); Sreal = float(cost.sum()); MDreal = float(costMD.sum())
print(json.dumps(dict(N=N, n=n, M=Mreal, S_real=Sreal / Mreal, MD_real=MDreal / Mreal, incid=len(rows_d))), flush=True)
def solve(th1, eps, c, obj, keep=False):
    Dmax = N ** th1 + 1e-9
    sel = rows_d <= Dmax
    dd, inv = np.unique(rows_d[sel], return_inverse=True); R = len(dd)
    A = csr_matrix((np.ones(sel.sum()), (inv, rows_m[sel])), shape=(R, n)); Ad = np.asarray(A.sum(1)).ravel()
    blk = np.floor(np.log2(dd)).astype(int); nb = blk.max() + 1
    Bm = csr_matrix((np.ones(R), (blk, np.arange(R))), shape=(nb, R)); bt = Bm @ Ad
    I = identity(R, format="csr")
    Aub = vstack([hstack([A, -I]), hstack([-A, -I]), hstack([csr_matrix((nb, n)), Bm])], format="csr")
    bub = np.concatenate([Ad, -Ad, eps * bt])
    cc = np.concatenate([obj, np.zeros(R)])
    bounds = [(0, 1 + c)] * n + [(0, None)] * R
    r = linprog(cc, A_ub=Aub, b_ub=bub, bounds=bounds, method="highs")
    if r.status != 0: return None
    w = r.x[:n]
    out = dict(th1=th1, eps=eps, cap=c, rows=int(R), val=round(float(r.fun) / Mreal, 4), M_w=round(float(w[rough].sum()) / Mreal, 4),
               prime_mass=round(float(w[rough & isp].sum()) / max(1, int((rough & isp).sum())), 4), mass=round(float(w.sum()) / n, 4), wmax=round(float(w.max()), 3))
    if keep:
        lam = -(r.ineqlin.marginals[:R]) + (r.ineqlin.marginals[R:2 * R])   # 对偶：行 d 的带号权
        out["_w"] = w; out["_lam"] = dict(zip(map(int, dd), map(float, lam)))
    return out
TH = [0.3, 0.4, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0]
res = []
for eps in [0.1, 0.03, 0.0]:
    for th in TH:
        o = solve(th, eps, cap, cost)
        if o is None: print("infeasible", th, eps); continue
        o["obj"] = "S(2/3)"; res.append(o); print(json.dumps(o), flush=True)
# 对照：只用 M−D（不带 T）
for th in [0.5, 0.75, 1.0]:
    o = solve(th, 0.03, cap, costMD); o["obj"] = "M-D"; res.append(o); print(json.dumps(o), flush=True)
# 存一个世界与对偶：ε=.03、θ1=.5（GRH 档位）与 θ1=.75
for th in [0.5, 0.75]:
    o = solve(th, 0.03, cap, cost, keep=True)
    w = o.pop("_w"); lam = o.pop("_lam")
    nz = {str(d): round(v, 6) for d, v in lam.items() if abs(v) > 1e-9}
    json.dump(dict(N=N, th1=th, eps=0.03, cap=cap, val=o["val"], m=ms, w=[round(float(x), 5) for x in w], lam=nz),
              open(os.path.join(D0, "world_%d_%s.json" % (K, th)), "w"))
    print("saved world th1=%s, dual support %d rows" % (th, len(nz)), flush=True)
json.dump(dict(N=N, cap=cap, M=Mreal, S_real=Sreal / Mreal, MD_real=MDreal / Mreal, rows=res), open(os.path.join(D0, "price_%d_%s.json" % (K, cap)), "w"), indent=0)
