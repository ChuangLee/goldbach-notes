# x/rev/gen/R2/lp_fake.py -- exact fake-world LP at one N.   RUN: tools/run-limited.sh -m 2 python3 x/rev/gen/R2/lp_fake.py N [B] [tau]
# Memory: sparse matrix rows <= N^th2/2 + N^.5/2, cols = #composite complements (N=65536: ~5700), nnz < 2e5: < 200 MB.
# unknown x_m in [-1,B] on composite complements m=N-p (world weight 1+x_m >= 0); prime complements get weight 0 (x=-1 fixed).
# constraints (all odd d):  Type I   d<=N^.5 : sum_{d|m} x_m = #{prime complements divisible by d}
#                                                    twisted  d<=N^th2: sum_{d|m} x_m lam(m/d) = sum_{prime compl, d|m} lam(m/d)
# tau>0: equalities relaxed to |row - rhs| <= tau*sqrt(A_d), A_d = #{complements divisible by d} (square-root remainder scale); tau=0 exact.
# [n] N=65536 tau=0: B=1 infeasible already with Type I alone (rigidity of exact data near d~sqrt N), B=5 feasible: exact matching is not the right test.
# feasible  <=> a prime-free world with exactly the real Type-I and lambda-twisted Type-I data exists at this N.
import sys, os, json, math, numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "pred")); import lib
N = int(sys.argv[1]); B = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0; tau = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0; S = lib.sieve(N); c = lib.ctx(N, "real")
m = c["m"]; isp = c["isp"]; lam = S["lam"]; comp = np.nonzero(~isp & (m > 1))[0]; pr = np.nonzero(isp)[0]; mc = m[comp]; mp = m[pr]; res = []
def rows(th, tw):
    R = []; rhs = []; tol = []
    for d in range(1, int(N ** th) + 1, 2):
        k = np.nonzero(mc % d == 0)[0]; kp = mp % d == 0; tol.append(tau * math.sqrt(len(k) + kp.sum()))
        if tw: R.append((k, lam[mc[k] // d].astype(float))); rhs.append(float(lam[mp[kp] // d].sum()))
        else: R.append((k, np.ones(len(k)))); rhs.append(float(kp.sum()))
    return R, rhs, tol
R1, b1, t1 = rows(0.5, False)
for th2 in (0.0, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8):
    R2, b2, t2 = rows(th2, True) if th2 > 0 else ([], [], []); R = R1 + R2; b = np.array(b1 + b2); t = np.array(t1 + t2)
    A = sp.csr_matrix((np.concatenate([v for _, v in R]), (np.concatenate([np.full(len(k), i) for i, (k, _) in enumerate(R)]), np.concatenate([k for k, _ in R]))), shape=(len(R), len(mc)))
    r = linprog(np.zeros(len(mc)), A_ub=sp.vstack([A, -A]), b_ub=np.concatenate([b + t, -(b - t)]), bounds=(-1, B), method="highs")
    row = dict(N=N, B=B, tau=tau, th2=th2, rows=len(R), cols=len(mc), feasible=bool(r.status == 0))
    if r.status == 0:
        x = r.x; Om = S["Om"][mc]; row["mass_by_Omega"] = {int(k): round(float(x[Om == k].sum()), 1) for k in range(2, 7)}; row["l1"] = round(float(np.abs(x).sum()), 1)
    res.append(row); print(json.dumps(row), flush=True)
p = os.path.dirname(os.path.abspath(__file__)) + "/lp_fake.jsonl"
open(p, "a").write("".join(json.dumps(r) + "\n" for r in res))
