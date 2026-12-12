# x/rev/gen/R2/lp_cap.py -- minimal weight cap B*(theta2,N) of a prime-free world.  RUN: tools/run-limited.sh -m 3 python3 x/rev/gen/R2/lp_cap.py N [tau] [th2,th2,...]
# Memory: sparse LP rows 2*(N^.5/2+N^th2/2)+cols, cols=#composite complements; N=2^18: 2e4 cols, nnz<1e6, HiGHS < 1 GB. N=2^22: 2.6e5 cols -> job for [B].
# LP: minimise t s.t. -1 <= x_m <= t on composite complements; |sum_{d|m} x_m - #{prime compl: d|m}| <= tau sqrt(A_d) (all odd d<=N^.5);
#     |sum_{d|m} x_m lam(m/d) - sum_{prime compl,d|m} lam(m/d)| <= tau sqrt(A_d) (all odd d<=N^th2).  B* = min t (None: infeasible for every cap).
# world weight = 1+x in [0,1+B*].  Hyperbola identity Lambda = (mu*log) split at sqrt m (Pan 1982; Huang-Li) makes th2=1/2 decisive; the curve below 1/2 is the datum.
import sys, os, json, math, numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "pred")); import lib
N = int(sys.argv[1]); tau = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
TH = [float(v) for v in sys.argv[3].split(",")] if len(sys.argv) > 3 else [0.0, 0.1, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5]
S = lib.sieve(N); c = lib.ctx(N, "real"); m = c["m"]; isp = c["isp"]; lam = S["lam"]; mc = m[~isp & (m > 1)]; mp = m[isp]; Om = S["Om"][mc]
def rows(th, tw):
    R = []; rhs = []; tol = []
    for d in range(1, int(N ** th) + 1, 2):
        k = np.nonzero(mc % d == 0)[0]; kp = mp % d == 0; tol.append(tau * math.sqrt(len(k) + kp.sum()))
        R.append((k, lam[mc[k] // d].astype(float) if tw else np.ones(len(k)))); rhs.append(float(lam[mp[kp] // d].sum()) if tw else float(kp.sum()))
    return R, rhs, tol
R1, b1, t1 = rows(0.5, False); n = len(mc); out = []
for th2 in TH:
    R2, b2, t2 = rows(th2, True) if th2 > 0 else ([], [], []); R = R1 + R2; b = np.array(b1 + b2); t = np.array(t1 + t2)
    A = sp.csr_matrix((np.concatenate([v for _, v in R]), (np.concatenate([np.full(len(k), i) for i, (k, _) in enumerate(R)]), np.concatenate([k for k, _ in R]))), shape=(len(R), n))
    Z = sp.csr_matrix((len(R), 1)); cap = sp.hstack([sp.identity(n, format="csr"), -sp.csr_matrix(np.ones((n, 1)))])
    r = linprog(np.r_[np.zeros(n), 1.0], A_ub=sp.vstack([sp.hstack([A, Z]), sp.hstack([-A, Z]), cap]), b_ub=np.concatenate([b + t, -(b - t), np.zeros(n)]),
                bounds=[(-1, None)] * n + [(0, None)], method="highs")
    row = dict(N=N, tau=tau, th2=th2, rows=len(R), cols=n, P=int(len(mp)), Bstar=round(float(r.x[-1]), 4) if r.status == 0 else None)
    if r.status == 0: x = r.x[:-1]; row["mass_by_Omega"] = {int(k): round(float(x[Om == k].sum()), 1) for k in range(2, 7)}
    out.append(row); print(json.dumps(row), flush=True)
open(os.path.dirname(os.path.abspath(__file__)) + "/lp_cap.jsonl", "a").write("".join(json.dumps(r) + "\n" for r in out))
