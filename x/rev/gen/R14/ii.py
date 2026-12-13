# [A] R14: 价格 LP 加 II 型行（算子范数割平面）。世界 w∈[0,2]，I 行 d≤√N 于 τ√A_d。
#   II 行在 m<=N^nu 上；N^.1663 >= 30 需 N >= 2^30，2^12..2^14 只有 1-2 行，算子范数由 m=3 一行的 l2 范数主导（s_real 不随 nu 变）。
# RUN: tools/run-limited.sh -m 3 python3 x/rev/gen/R14/ii.py <logN> -> x/rev/gen/R14/ii_<logN>.json
import sys, os, json, math, numpy as np
from scipy.sparse import csr_matrix, vstack
from scipy.optimize import linprog
D0 = os.path.dirname(os.path.abspath(__file__)); K = int(sys.argv[1]); N = 1 << K; rng = np.random.default_rng(0)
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
ms = [N - p for p in range(3, N - 1) if mf[p] == p]; n = len(ms); pos = {m: i for i, m in enumerate(ms)}; y = N ** .25; rt = N ** .5
cost = np.zeros(n); rough = np.zeros(n, bool); rm = []; rd = []
for i, m in enumerate(ms):
    f = fac(m)
    if f[0] > y: rough[i] = True; cost[i] = 1 - sum(1 for q in f if q <= rt) + 2 * (len(f) == 3)
    ds = {1}
    for q in f: ds |= {d * q for d in ds}
    for d in ds:
        if d <= rt: rm.append(i); rd.append(d)
M = int(rough.sum()); dd, inv = np.unique(rd, return_inverse=True); A = csr_matrix((np.ones(len(rd)), (inv, rm)), shape=(len(dd), n)); Ad = np.asarray(A.sum(1)).ravel()
rho0 = np.zeros(N + 1)
for k in range(1, N, 2):
    r = 1.0
    for q in set(fac(k)): r *= (q - 1) / (q - 2)
    rho0[k] = r
ind = np.zeros(N + 1); ind[ms] = 1; rho0 *= ind.sum() / rho0.sum()
def run(nu, c, tau=1.0, rounds=120):
    # II 行 = 算子范数：R(w)[m,n] = w(mn)1_C(mn) - rho(mn)，m 奇 3..N^nu；约束 ||R(w)|| <= c ||R(1)||。分离 = 顶奇异对，割 u^T R(w) v <= c s 对 w 线性。
    mm = np.arange(3, int(N ** nu) + 1, 2); nn = np.arange(3, N // 3 + 1, 2)
    if len(mm) < 2: return dict(nu=nu, c=c, rows_m=len(mm), status="skip")
    P = np.outer(mm, nn); ok = P < N; P = np.where(ok, P, 0); idx = np.full(P.shape, -1)
    for a in range(len(mm)):
        for b in np.nonzero(ok[a])[0]: idx[a, b] = pos.get(int(P[a, b]), -1)
    cell = idx >= 0; ca, cb = np.nonzero(cell); ci = idx[cell]; base = -np.where(ok, rho0[P], 0.0)
    def R(w):
        X = base.copy(); X[ca, cb] += w[ci]; return X
    s = np.linalg.norm(R(np.ones(n)), 2); G = [A, -A]; h = [Ad + tau * np.sqrt(Ad), -Ad + tau * np.sqrt(Ad)]; val = None
    for r in range(rounds):
        res = linprog(cost, A_ub=vstack(G, format="csr"), b_ub=np.concatenate(h), bounds=[(0, 2)] * n, method="highs")
        if res.status: return dict(nu=nu, c=c, rows_m=len(mm), cells=int(cell.sum()), s_real=round(float(s), 3), status="infeasible", rounds=r)
        w = res.x; val = res.fun / M; U, S, Vt = np.linalg.svd(R(w), full_matrices=False)
        if S[0] <= c * s * 1.002 or val > 1e-6:
            return dict(nu=nu, c=c, rows_m=len(mm), cells=int(cell.sum()), s_real=round(float(s), 3), minS=round(val, 4), op_ratio=round(float(S[0] / s), 3), rounds=r, status="converged" if S[0] <= c * s * 1.002 else "certified >0")
        for j in range(min(4, len(S))):
            if S[j] <= c * s: break
            coef = U[ca, j] * Vt[j, cb]; const = float(U[:, j] @ base @ Vt[j])
            G.append(csr_matrix((coef, (np.zeros(len(ci), int), ci)), shape=(1, n))); h.append(np.array([c * s - const]))
    return dict(nu=nu, c=c, rows_m=len(mm), cells=int(cell.sum()), s_real=round(float(s), 3), minS=round(val, 4), op_ratio=round(float(S[0] / s), 3), rounds=rounds, status="round limit (lower bound on minS)")
out = []
for nu in [0.1663, 0.2, 0.25, 0.33, 0.4, 0.5]:
    for c in [3.0, 2.0, 1.5, 1.2, 1.0]:
        o = run(nu, c); out.append(o); print(json.dumps(o), flush=True)
        if o.get("status") in ("certified >0", "infeasible", "skip"): break
json.dump(dict(N=N, M=M, rows=out), open(os.path.join(D0, "ii_%d.json" % K), "w"), indent=0)
