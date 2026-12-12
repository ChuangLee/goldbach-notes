# x/rev/gen/R7/energy.py -- L2 capacity of the prime-free selector polytope: E2*(F) = min sum_C w^2 / sum_C 1 over worlds passing I(1/2) [+ T(th2)] [+ leaf set F], R tolerance (tau=1).
#   w = 1+x on composite complements, 0 on prime ones.  x^2 by its epigraph with tangents (piecewise-linear lower model; reported value recomputed from x).
#   floor (Cauchy-Schwarz with the d=1 row): E2 >= (|C| - sqrt|C|)^2 / (|C| (|C|-P)).   bang-bang min-cap world: E2 = 1 + B*.
#   link to the operator-norm II leaf SPEC(c) of gen/R4/spec.py: ||R_W||_F^2/||R||_F^2 ~ (E2 - rho)/(1 - rho); iidiag.jsonl shows ||R_W||_op/s_K tracks the Frobenius ratio.
# RUN: tools/run-limited.sh -m 2 python3 x/rev/gen/R7/energy.py N      N=16384: ~1 min ; N=65536 -> [B]
import sys, os, json, math, numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.normpath(os.path.join(H, "..", "R6")))
from c6 import W6, r3
N = int(sys.argv[1]); q = W6(N); n = q.n; out = []; OUT = os.path.join(H, "energy.jsonl"); assert os.path.dirname(os.path.realpath(OUT)) == os.path.realpath(H)
KN = [-1, -0.75, -0.5, -0.25, 0, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 9, 14, 22, 40]; nC = q.npc; P = q.npr
def emit(d): d = dict(N=N, **d); out.append(d); print(json.dumps(d), flush=True)
def qp(fixed, hard=()):
    A = np.array([r for r, _, _ in fixed]); b = np.array([v for _, v, _ in fixed]); t = np.array([v for _, _, v in fixed]); k = len(A); Z = sp.csr_matrix((k, n)); I = sp.identity(n, format="csr")
    B = [sp.hstack([sp.csr_matrix(A), Z]), sp.hstack([sp.csr_matrix(-A), Z])]; rhs = [b + t, -(b - t)]
    for g, h in hard: B.append(sp.hstack([sp.csr_matrix(g[None, :]), sp.csr_matrix((1, n))])); rhs.append([h])
    for a in KN: B.append(sp.hstack([2 * a * I, -I])); rhs.append(np.full(n, a * a))
    r = linprog(np.r_[np.zeros(n), np.ones(n)], A_ub=sp.vstack(B).tocsr(), b_ub=np.concatenate([np.asarray(v, float) for v in rhs]), bounds=[(-1, None)] * n + [(0, None)] * n, method="highs")
    if r.status != 0: return None
    x = r.x[:n]; w = 1 + x[q.col]; E2 = float((w ** 2).sum()) / nC; pr = q.profile(x)
    return dict(E2=r3(E2), E2_over_mass=r3(float((w ** 2).sum() / w.sum())), max_w=r3(float(w.max())), zero=r3(float((w < 1e-7).mean())), shares={k_: pr[k_]["share"] for k_ in pr if k_ in "23456"}, x=x)
emit(dict(mode="floor", C=nC, P=P, E2_floor=r3((nC - math.sqrt(nC)) ** 2 / (nC * (nC - P))), E2_floor_exact_mass=r3(nC / (nC - P))))
L = q.leaves(0.1); I = q.I5
for th in (0.0, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45):
    D = I + (q.T(th) if th > 0 else []); r = qp(D); B0, _ = q.s.solve(D, mode="cap")
    rec = dict(mode="T", th2=th, Bstar=r3(B0), E2_bangbang=None if B0 is None else r3(1 + B0))
    if r is not None: r.pop("x"); rec.update(r)
    emit(rec)
for nm in ("T1P", "T1s", "T5q", "TSF", "ODDc", "W635", "CN3s", "OL4", "WZ3"):
    k, rows = L[nm]; r = qp(I + (rows if k == "fixed" else []), hard=rows if k == "hard" else ())
    rec = dict(mode="leaf", leaf=nm)
    if r is not None:
        x = r.pop("x"); rec.update(r); hd = q.holds(L, x); rec["holds"] = [a for a in L if hd[a]]
    emit(rec)
open(OUT, "a").write("".join(json.dumps(r) + "\n" for r in out))
