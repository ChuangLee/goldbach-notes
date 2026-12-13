# [A] R13: 在 R12 的价格 LP 上加 λ 扭行（d≤N^θ2，|Σ_{d|m} wλ − 真值| ≤ τ√A_d），看 min S_X01。
# RUN: tools/run-limited.sh -m 3 python3 x/rev/gen/R13/twist.py <logN> -> x/rev/gen/R13/twist_<logN>.json
import sys, os, json, math, numpy as np
from scipy.sparse import csr_matrix, vstack, hstack, identity, diags
from scipy.optimize import linprog
D0 = os.path.dirname(os.path.abspath(__file__))
K = int(sys.argv[1]); N = 1 << K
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
ms = [N - p for p in range(3, N - 1) if mf[p] == p]; n = len(ms); y = N ** .25; rt = N ** .5
cost = np.zeros(n); rough = np.zeros(n, bool); lam = np.zeros(n); rm = []; rd = []
for i, m in enumerate(ms):
    f = fac(m); lam[i] = (-1) ** len(f)
    if f[0] > y: rough[i] = True; cost[i] = 1 - sum(1 for q in f if q <= rt) + 2 * (len(f) == 3)
    ds = {1}
    for q in f: ds |= {d * q for d in ds}
    for d in ds: rm.append(i); rd.append(d)
rm = np.array(rm); rd = np.array(rd); M = int(rough.sum())
def rows(th):
    sel = rd <= N ** th + 1e-9; dd, inv = np.unique(rd[sel], return_inverse=True)
    A = csr_matrix((np.ones(sel.sum()), (inv, rm[sel])), shape=(len(dd), n)); return A, np.asarray(A.sum(1)).ravel()
def solve(th1, tau1, th2, tau2, cap=1.0):
    A, Ad = rows(th1); R = len(Ad); blocks = [A]; rhs = [Ad]; tol = [tau1 * np.sqrt(Ad)]
    if th2 is not None:
        B, Bd = rows(th2); T = B @ diags(lam); blocks.append(T); rhs.append(np.asarray(T.sum(1)).ravel()); tol.append(tau2 * np.sqrt(Bd))
    G = vstack(blocks, format="csr"); b = np.concatenate(rhs); t = np.concatenate(tol)
    r = linprog(cost, A_ub=vstack([G, -G], format="csr"), b_ub=np.concatenate([b + t, -b + t]), bounds=[(0, 1 + cap)] * n, method="highs")
    return None if r.status else round(float(r.fun) / M, 4)
out = []
for th1, tau1, th2, tau2 in [(1.0, 1.0, None, 0), (1.0, 1.0, 0.0, 1.0), (0.5, 1.0, 0.0, 1.0), (0.5, 1.0, 0.25, 1.0), (0.5, 1.0, 0.5, 1.0), (0.5, 1.0, 0.5, 2.0), (0.0, 1.0, 0.5, 1.0), (0.5, 1.0, 0.35, 1.0), (1.0, 1.0, 0.5, 1.0), (0.5, 1.0, 0.75, 1.0), (0.5, 1.0, 1.0, 1.0)]:
    v = solve(th1, tau1, th2, tau2); row = dict(th1=th1, tau1=tau1, th2=th2, tau2=tau2, minS=v); out.append(row); print(json.dumps(row), flush=True)
json.dump(dict(N=N, M=M, S_real=float(cost.sum()) / M, rows=out), open(os.path.join(D0, "twist_%d.json" % K), "w"), indent=0)
