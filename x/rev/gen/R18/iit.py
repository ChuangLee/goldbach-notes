#!/usr/bin/env python3
# [A] R18: tau_II* = min over prime-free ledger worlds (Type-I rows d<=sqrt N at tau sqrt(A_d), cost(w)<=0) of ||R(w)||_op / ||R(1)||_op.
# Kelley cutting planes on (w,t): every LP value is a valid lower bound. LB > 1 => no prime-free world is as II-regular as the real one.
# usage: iit.py K nu [rounds]
import sys, os, json, numpy as np
from scipy.sparse import csr_matrix, vstack, hstack
from scipy.optimize import linprog
K = sys.argv[1]; nu = float(sys.argv[2]); rounds = int(sys.argv[3]) if len(sys.argv) > 3 else 300
D0 = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(D0, "../R14/ii.py")).read().split("def run(")[0]
sys.argv = ["ii.py", K]; exec(src)
mm = np.arange(3, int(N ** nu) + 1, 2); nn = np.arange(3, N // 3 + 1, 2)
P = np.outer(mm, nn); ok = P < N; P = np.where(ok, P, 0); idx = np.full(P.shape, -1)
for a in range(len(mm)):
    for b in np.nonzero(ok[a])[0]: idx[a, b] = pos.get(int(P[a, b]), -1)
cell = idx >= 0; ca, cb = np.nonzero(cell); ci = idx[cell]; base = -np.where(ok, rho0[P], 0.0)
def R(w):
    X = base.copy(); X[ca, cb] += w[ci]; return X
s = np.linalg.norm(R(np.ones(n)), 2); tau = 1.0
Z = csr_matrix((A.shape[0], 1))
G = [hstack([A, Z]), hstack([-A, Z]), csr_matrix(np.concatenate([cost, [0.0]]).reshape(1, -1))]
h = [Ad + tau * np.sqrt(Ad), -Ad + tau * np.sqrt(Ad), np.array([0.0])]
obj = np.zeros(n + 1); obj[-1] = 1; best = 1e9; lb = 0.0; hist = []
for r in range(rounds):
    res = linprog(obj, A_ub=vstack(G, format="csr"), b_ub=np.concatenate(h), bounds=[(0, 2)] * n + [(0, None)], method="highs")
    if res.status: print(json.dumps(dict(status="infeasible", round=r))); break
    w = res.x[:n]; lb = res.x[-1]; U, S, Vt = np.linalg.svd(R(w), full_matrices=False); best = min(best, S[0])
    if r % 20 == 0 or best - lb < 1e-3 * s: hist.append([r, round(lb / s, 4), round(best / s, 4)])
    if best - lb < 1e-3 * s: break
    for j in range(min(6, len(S))):
        if S[j] <= lb + 1e-9: break
        coef = U[ca, j] * Vt[j, cb]; const = float(U[:, j] @ base @ Vt[j])
        G.append(csr_matrix((np.concatenate([coef, [-1.0]]), (np.zeros(len(ci) + 1, int), np.concatenate([ci, [n]]))), shape=(1, n + 1))); h.append(np.array([-const]))
out = dict(N=N, nu=nu, rows_m=len(mm), cells=int(cell.sum()), s_real=round(float(s), 3), lower=round(float(lb / s), 4), upper=round(float(best / s), 4), rounds=r, hist=hist)
print(json.dumps(out)); open(os.path.join(D0, "iit_%s_%s.json" % (K, nu)), "w").write(json.dumps(out))
