# x/rev/gen/R7/ii.py -- where the operator-norm II leaf SPEC(c) (gen/R4/spec.py, [B] bus 75) sits in the ledger lattice.
#   cstar(th2) = min over prime-free worlds passing I(1/2)+T(th2) (R tolerance, tau=1) of max_K ||R_W||_op / s_K     (Kelley cuts on top-k singular pairs)
#   SPEC(c) with T(th2) has no world  <=>  cstar(th2) > c.   dual of the last LP: Y_K = sum y_i u_i v_i^T ; F_Y(m) = sum_K sum_{kl=m} Y_K[k,l]  (a function on the reflected end)
#   F_Y regressed on ledger atoms (Omega layers x smallest-factor band, lambda, rough supports); named bilinear rows (alpha x beta) alone and together.
# RUN: tools/run-limited.sh -m 2 python3 x/rev/gen/R7/ii.py N [cstar|named|kill] [maxit]      N=16384: < 0.5 GB
import sys, os, json, math, numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.normpath(os.path.join(H, "..", "R6")))
from c6 import W6, r3
N = int(sys.argv[1]); modes = sys.argv[2].split(",") if len(sys.argv) > 2 else ["cstar", "named"]; maxit = int(sys.argv[3]) if len(sys.argv) > 3 else 120
q = W6(N); s = q.s; n = q.n; S = s.S; lamf = S["lam"].astype(float); Omf = S["Om"]; mff = S["mf"]; out = []
OUT = os.path.join(H, "ii.jsonl"); assert os.path.dirname(os.path.realpath(OUT)) == os.path.realpath(H)
def emit(d): d = dict(N=N, **d); out.append(d); print(json.dumps(d), flush=True)
g = np.ones(N + 1)
for p in range(3, N + 1, 2):
    if mff[p] == p and N % p: g[p::p] *= (p - 1) / (p - 2)
odd = np.arange(1, N, 2); odd = odd[np.gcd(odd, N) == 1]; inC = np.zeros(N + 1, bool); inC[q.m] = True; c0 = inC[odd].sum() / g[odd].sum(); rho = np.zeros(N + 1); rho[odd] = c0 * g[odd]
sq = int(round(N ** .5)); blocks = []
for K in (sq // 2, sq // 4, sq // 8):
    ks = np.arange(K + 1, 2 * K + 1); ks = ks[ks % 2 == 1]; Lmax = N // (K + 1); R = np.zeros((len(ks), Lmax + 1)); ent = []
    for i, k in enumerate(ks):
        l = np.arange(1, N // k + 1); mm = k * l; ok = (mm % 2 == 1) & (np.gcd(mm, N) == 1); R[i, l[ok]] = inC[mm[ok]] - rho[mm[ok]]
        for ll in l[ok & inC[mm]]:
            j = s.pos[k * ll]
            if j >= 0: ent.append((i, ll, j))
    ent = np.array(ent); blocks.append(dict(K=K, ks=ks, L=Lmax, R=R, ent=ent, s=float(np.linalg.norm(R, 2))))
def RW(b, x):
    M = b["R"].copy(); e = b["ent"]; np.add.at(M, (e[:, 0], e[:, 1]), x[e[:, 2]]); return M
def gv(b, u, v):
    e = b["ent"]; o = np.zeros(n); np.add.at(o, e[:, 2], u[e[:, 0]] * v[e[:, 1]]); return o
def rows(th): return q.I5 + (q.T(th) if th > 0 else [])
def lp(D, cuts, cap=200.0, fixc=None, obj="c"):
    A = np.array([r for r, _, _ in D]); b = np.array([v for _, v, _ in D]); t = np.array([v for _, _, v in D]); Z = np.zeros((len(A), 1))
    B = [np.hstack([A, Z]), np.hstack([-A, Z])]; rhs = [b + t, -(b - t)]
    if cuts:
        G = np.array([c[0] for c in cuts]); B.append(np.hstack([G, -np.array([[c[2]] for c in cuts])])); rhs.append(-np.array([c[1] for c in cuts]))
    cost = np.zeros(n + 1); cost[n] = 1
    r = linprog(cost, A_ub=sp.csr_matrix(np.vstack(B)), b_ub=np.concatenate(rhs), bounds=[(-1, cap)] * n + [(0, None)], method="highs")
    return r if r.status == 0 else None
def cstar(th, topk=6, tol=0.004):
    D = rows(th); cuts = []; r = lp(D, cuts); it = 0
    if r is None: return None
    while it < maxit:
        x = r.x[:n]; c = r.x[n]; new = 0; worst = 0
        for b in blocks:
            U, Sg, Vt = np.linalg.svd(RW(b, x), full_matrices=False); worst = max(worst, Sg[0] / b["s"])
            for j in range(topk):
                if Sg[j] > (c + tol) * b["s"]: u = U[:, j]; v = Vt[j]; cuts.append((gv(b, u, v), float(u @ b["R"] @ v), b["s"], blocks.index(b), u, v)); new += 1
        if not new: break
        r = lp(D, cuts); it += 1
    x = r.x[:n]; c = float(r.x[n]); nD = len(D); y = -r.ineqlin.marginals; yI = y[:nD] - y[nD:2 * nD]; yc = y[2 * nD:]
    return dict(th=th, c_lower=c, c_upper=float(worst), it=it, cuts=len(cuts), x=x, yrow=yI, yc=yc, cut=cuts, D=D)
def atoms():
    mc = q.mc; lg = np.log(q.mf) / math.log(N); Om = q.Om; A = {}
    for o in range(2, 7): A["Om%d" % o] = 1.0 * (Om == o)
    A["lam"] = q.lam; A["one"] = np.ones(len(mc))
    for u in (3, 4, 5): Sx = (q.mf ** u > N); A["S%d" % u] = 1.0 * Sx; A["lamS%d" % u] = q.lam * Sx; A["W3S%d" % u] = 1.0 * ((Om == 3) & Sx)
    A["Om3_pmin>.3"] = 1.0 * ((Om == 3) & (lg > 0.3)); A["Om3_pmin<=.3"] = 1.0 * ((Om == 3) & (lg <= 0.3)); A["Om2_pmin>.3"] = 1.0 * ((Om == 2) & (lg > 0.3)); A["Om2_pmin<=.3"] = 1.0 * ((Om == 2) & (lg <= 0.3))
    return A
def r2(F, cols):
    X = np.array(cols).T; co, *_ = np.linalg.lstsq(X, F, rcond=None); res = F - X @ co; return 1 - float(res @ res) / max(1e-12, float(F @ F)), co
if "cstar" in modes:
    A = atoms(); ths = [0.0, 0.1, 0.15, 0.2, 0.25, 0.3] if N <= 16384 else [0.0, 0.2, 0.3]
    for th in ths:
        r = cstar(th)
        if r is None: emit(dict(mode="cstar", th2=th, status="base dead")); continue
        x = r["x"]; F = np.zeros(n); Yn = [0.0] * 3; rk = [0] * 3
        for (gg, const, sK, bi, u, v), yi in zip(r["cut"], r["yc"]):
            if yi > 1e-12: F += yi * gg; Yn[bi] += yi; rk[bi] += 1
        Fc = F[q.col]; pr = q.profile(x); rec = dict(mode="cstar", th2=th, c_lower=r3(r["c_lower"]), c_upper=r3(r["c_upper"]), it=r["it"], cuts=r["cuts"], dual_mass_by_block=[r3(v) for v in Yn], active_dirs=rk,
                   world_shares={k: pr[k]["share"] for k in pr if k in "234567"}, world_cap=r3(float(x.max())))
        if Fc @ Fc > 0:
            rec["F_corr"] = {k: r3(float(np.corrcoef(Fc, a)[0, 1])) if a.std() > 0 else None for k, a in A.items()}
            rec["F_R2"] = {"Om layers": r3(r2(Fc, [A["Om%d" % o] for o in range(2, 7)])[0]), "lam+one": r3(r2(Fc, [A["lam"], A["one"]])[0]),
                           "ledger u=3 (S3,lamS3,W3S3)": r3(r2(Fc, [A["S3"], A["lamS3"], A["W3S3"]])[0]), "Om x pmin(.3)": r3(r2(Fc, [A[k] for k in A if "pmin" in k] + [A["Om4"], A["Om5"], A["Om6"]])[0])}
            lay = {}
            for o in range(2, 7):
                kk = q.Om == o
                if kk.any(): lay[str(o)] = [r3(float(Fc[kk].mean())), r3(float(Fc[kk].sum() / max(1e-12, abs(Fc).sum())))]
            rec["F_by_layer_mean_share"] = lay
            yT = r["yrow"][len(q.I5):]; rec["dual_T"] = [r3(v) for v in yT[:12]]; rec["dual_I_l1"] = r3(float(abs(r["yrow"][:len(q.I5)]).sum())); rec["dual_T_l1"] = r3(float(abs(yT).sum()))
        emit(rec)
if "named" in modes:
    al = {"1": lambda k: np.ones(len(k)), "lam": lambda k: lamf[k], "P": lambda k: 1.0 * (mff[k] == k), "mu": lambda k: lamf[k] * np.array([all(int(v) % (p * p) for p in range(3, int(v ** .5) + 1, 2)) for v in k])}
    def bvec(name, L):
        l = np.arange(L + 1); l[0] = 1
        o = {"1": np.ones(L + 1), "lam": lamf[l], "P": 1.0 * ((mff[l] == l) & (l > 1)), "Om2": 1.0 * (Omf[l] == 2), "Om2r": 1.0 * ((Omf[l] == 2) & (mff[l].astype(float) ** (1 / 0.3) > N)), "Pr": 1.0 * ((mff[l] == l) & (l.astype(float) ** (1 / 0.3) > N))}[name].copy(); o[0] = 0; return o
    pairs = [(a, b) for a in al for b in ("1", "lam", "P", "Om2", "Om2r", "Pr")]
    def nrow(b, a, bn):
        u = al[a](b["ks"]); v = bvec(bn, b["L"]); nu = np.linalg.norm(u); nv = np.linalg.norm(v)
        if nu == 0 or nv == 0: return None
        u = u / nu; v = v / nv; return gv(b, u, v), float(u @ b["R"] @ v), b["s"]
    for th in ([0.0, 0.2, 0.3] if N <= 16384 else [0.3]):
        D = rows(th); B0, r0 = s.solve(D, mode="cap")
        if B0 is None: continue
        x0 = r0.x[:n]; tab = {}; allc = []
        for a, bn in pairs:
            vals = []; hard = []
            for b in blocks:
                nr = nrow(b, a, bn)
                if nr is None: continue
                gg, const, sK = nr; vals.append(r3((float(gg @ x0) + const) / sK)); hard += [(gg, sK - const), (-gg, sK + const)]
            v, _ = s.solve(D, mode="cap", hard=hard); allc += hard
            tab[a + "x" + bn] = dict(base_world_ratio=vals, Bstar=r3(v))
        v, _ = s.solve(D, mode="cap", hard=allc)
        emit(dict(mode="named", th2=th, B0=r3(B0), pairs=tab, Bstar_all_named=r3(v), unit="ratio = alpha^T R_W beta / (s_K |alpha||beta|); SPEC(1) demands |ratio|<=1"))
if "kill" in modes:      # SPEC row of the kill matrix: block norm ratios of the stored ledger worlds (programs in pred/worlds)
    WD = os.path.normpath(os.path.join(H, "..", "..", "pred", "worlds")); sys.path.insert(0, WD); import led
    for c in led.catalog():
        if c["N"] != N: continue
        wt = led.selector(c["id"], N, q.m, q.w["isp"], S["mf"]); x = np.zeros(n); x[q.col] = wt[q.c] - 1
        emit(dict(mode="kill", id=c["id"], eps=c["eps"], holds=c["holds"], cut=c.get("cut"), drop=c.get("drop"), spec_ratio=[r3(np.linalg.norm(RW(b, x), 2) / b["s"]) for b in blocks]))
open(OUT, "a").write("".join(json.dumps(r) + "\n" for r in out))
