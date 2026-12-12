# x/rev/gen/R4/wall.py -- the 1/3 and 1/5 walls as explicit worlds.
#   (a) profile of the LP-optimal prime-free world under I(1/2)+T(th2) [+CNT3]: where the prime mass goes, by (Omega, rough = P^-(m) > N^th2)
#   (b) cell-constant worlds (pred/worlds/cell.py): B*_cell(th2) = min cap over worlds that are functions of the factor-size pattern only; table saved as a program
#   (c) closed-form p3 world: weight 1+1/c3 on rough P3; residuals of I and T rows in sigma; c3 empirical and c3 limit = int int_{th<t1<t2<t3, t1+t2+t3=1} dt1 dt2/(t1 t2 t3)
# RUN: tools/run-limited.sh -m 3 python3 x/rev/gen/R4/wall.py N        memory as gen/R3/price.py
import sys, os, json, math, numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
from common import LP, H
sys.path.insert(0, os.path.join(H, "..", "..", "pred", "worlds")); import cell
N = int(sys.argv[1]); s = LP([N]); w = s.W[0]; m = w["m"]; isp = w["isp"]; c = ~isp; mc = m[c]; Om = s.S["Om"]; mf = s.S["mf"]; n = s.n; npr = int(isp.sum()); out = []; G = 10
def emit(d): d = dict(mode="wall", N=N, **d); out.append(d); print(json.dumps(d), flush=True)
r3 = lambda v: None if v is None else round(float(v), 4)
def c3lim(th, K=600):
    if th >= 1 / 3: return 0.0
    t1 = np.linspace(th, 1 / 3, K + 1); t1 = (t1[1:] + t1[:-1]) / 2; tot = 0.0
    for a in t1:
        hi = (1 - a) / 2
        if hi <= a: continue
        t2 = np.linspace(a, hi, K + 1); t2 = (t2[1:] + t2[:-1]) / 2; tot += ((1 / (a * t2 * (1 - a - t2))).sum() * (hi - a) / K) * (1 / 3 - th) / K
    return tot
def c5lim(th, K=40):                       # 5 factors all > th, crude midpoint rule on the simplex t1<t2<t3<t4<t5
    if th >= 0.2: return 0.0
    rng = np.random.default_rng(1); M = 400000; u = rng.dirichlet(np.ones(5), M); ok = u.min(1) > th    # uniform on simplex: density 4!; ordered region = 1/5! of it
    return float((ok / u.prod(1)).mean() / math.factorial(4) / math.factorial(5))
keys = [cell.key(v, mf, N, G) for v in mc]; uk = sorted(set(keys)); kid = {k: i for i, k in enumerate(uk)}; Z = sp.csr_matrix((np.ones(n), (s.pos[mc], [kid[k] for k in keys])), shape=(n, len(uk)))
def cellsolve(rows):
    A = np.array([r for r, _, _ in rows]) @ Z; b = np.array([v for _, v, _ in rows]); t = np.array([v for _, _, v in rows]); nc = len(uk)
    M = sp.vstack([sp.csr_matrix(np.hstack([A, np.zeros((len(A), 1))])), sp.csr_matrix(np.hstack([-A, np.zeros((len(A), 1))])), sp.hstack([sp.identity(nc), -sp.csr_matrix(np.ones((nc, 1)))])]).tocsr()
    r = linprog(np.r_[np.zeros(nc), 1.0], A_ub=M, b_ub=np.r_[b + t, -(b - t), np.zeros(nc)], bounds=[(-1, None)] * nc + [(0, None)], method="highs")
    return (float(r.fun), r.x[:nc]) if r.status == 0 else (None, None)
def celltau(rows):                               # min tolerance multiple at which a cell-constant prime-free world exists (cap free)
    A = np.array([r for r, _, _ in rows]) @ Z; b = np.array([v for _, v, _ in rows]); t = np.array([v for _, _, v in rows])[:, None]; nc = len(uk)
    r = linprog(np.r_[np.zeros(nc), 1.0], A_ub=np.vstack([np.hstack([A, -t]), np.hstack([-A, -t])]), b_ub=np.r_[b, -b], bounds=[(-1, None)] * nc + [(0, None)], method="highs")
    return float(r.fun) if r.status == 0 else None
I = s.fam("I", w, 0.5); C3 = s.fam("CNT3", w); OmC = Om[mc]; col = s.pos[mc]
emit(dict(cells=len(uk), cols=n, primes=npr, c3_lim={str(t): r3(c3lim(t)) for t in (0.1, 0.15, 0.2, 0.25, 0.28, 0.3, 0.32)}, c5_lim={str(t): r3(c5lim(t)) for t in (0.1, 0.14, 0.16, 0.18)}))
for th in (0.2, 0.25, 0.3, 0.35, 0.4):
    T = s.fam("T", w, th); y = N ** th; rough = mf[mc] > y
    for tag, extra in (("", []), ("+CNT3", C3)):
        v, r = s.solve(I + T + extra, mode="cap")
        d = dict(th2=th, tag=tag, Bstar=r3(v))
        if v is not None:
            x = r.x[:n][col]; prof = {}
            for o in range(2, 7):
                for rg in (0, 1):
                    k = (OmC == o) & (rough == bool(rg))
                    if k.sum(): prof["%d%s" % (o, "r" if rg else "s")] = [int(k.sum()), r3(x[k].mean()), r3(x[k].sum() / npr)]      # [count, mean x, share of the prime mass]
            d["profile"] = prof; d["odd_rough_share"] = r3(x[(OmC % 2 == 1) & rough].sum() / npr); d["at_cap"] = r3((x > v - 1e-6).mean()); d["at_zero"] = r3((x < -1 + 1e-6).mean())
        vc, xc = cellsolve(I + T + extra); d["Bstar_cell"] = r3(vc); d["taustar_cell"] = r3(celltau(I + T + extra))
        tsc = 1.0
        if vc is None and not tag and d["taustar_cell"] is not None:      # no cell world at tau=1: save the one at 1.02*taustar_cell
            tsc = 1.02 * d["taustar_cell"]; vc, xc = cellsolve([(r_, b_, tsc * t_) for r_, b_, t_ in I + T]); d["Bstar_cell_at_tau"] = [r3(tsc), r3(vc)]
        if vc is not None and not tag:
            json.dump(dict(N=N, th2=th, G=G, tau=tsc, cap=vc, w={k: round(1 + float(xc[i]), 5) for k, i in kid.items() if abs(xc[i]) > 1e-9}), open(os.path.join(H, "..", "..", "pred", "worlds", "cell_%d_%g.json" % (N, th)), "w"))
        if not tag:                              # closed-form p3 world: residuals in sigma
            wp, c3 = cell.p3(N, th, m, isp, mf, Om); xx = np.zeros(n); xx[col] = wp[c] - 1
            res = [abs(float(r_ @ xx) - b) / t for r_, b, t in I]; resT = [abs(float(r_ @ xx) - b) / t for r_, b, t in T]
            d["p3"] = dict(c3_emp=r3(c3), cap=r3(1 / c3) if c3 > 0 else None, I_max_sigma=r3(max(res)), I_rows_over_1=int(sum(v_ > 1 for v_ in res)), T_max_sigma=r3(max(resT)), T_rows_over_1=int(sum(v_ > 1 for v_ in resT)))
        emit(d)
open(H + "/wall.jsonl", "a").write("".join(json.dumps(r) + "\n" for r in out))
