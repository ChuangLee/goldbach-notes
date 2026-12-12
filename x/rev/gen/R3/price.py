# x/rev/gen/R3/price.py -- machine pricing of leaves on the fake-world polytope.
# RUN: tools/run-limited.sh -m 3 python3 x/rev/gen/R3/price.py <mode> N [args]    modes: fam | leaf | share | dual
# Memory: dense rows x cols float64; N=65536: cols 5671, rows<=2500 -> 115 MB x 3 copies < 0.5 GB. N=2^18: cols 2e4, rows 4e3 -> 2 GB (job for [B]). N>=2^20 -> [B].
# World: w(m)=0 on prime complements, 1+x_m on composite complements m=N-p, x>=-1.  Datum f: |sum_comp x f - sum_prime f| <= tau*sqrt(sum_all f^2).
#   Bstar(F|th2) = min cap t (x<=t) under I(1/2)+T(th2)+F at tau=1          (None = no prime-free world)
#   taustar(F)   = min tau_F under I(1/2) at tau=1, x<=1, F at tau_F        (sigmas by which the best sieve-type world misses F)
#   leaf gap     = min_fake Phi/M - Phi_real/M, Phi=sum w g  (leaf: Phi<=0); separates iff min_fake Phi >= 0
import sys, os, json, math, numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "..", "pred")); import lib
def setup(Ns):
    X = max(Ns); S = lib.sieve(X); tau = np.zeros(X + 1, np.int32)
    for d in range(1, X + 1): tau[d::d] += 1
    n = np.arange(X + 1); chi4 = np.array([0, 1, 0, -1])[n % 4]; chi8 = np.array([0, 1, 0, 1, 0, -1, 0, -1])[n % 8]
    r4 = np.zeros(X + 1); r8 = np.zeros(X + 1)
    for d in range(1, X + 1, 2): r4[d::d] += chi4[d]; r8[d::d] += chi8[d]
    S.update(tau=tau, r4=r4, r8=r8); W = []
    for N in Ns:
        c = lib.ctx(N, "real"); m = c["m"]; k = m > 1; W.append(dict(N=N, m=m[k], isp=c["isp"][k], p=c["p"][k]))
    U = np.unique(np.concatenate([w["m"][~w["isp"]] for w in W])); pos = np.full(X + 1, -1); pos[U] = np.arange(len(U))
    return S, W, U, pos
class LP:
    def __init__(s, Ns):
        s.S, s.W, s.U, s.pos = setup(Ns); s.n = len(s.U)
    def row(s, w, f):            # f: array over w["m"] -> (dense row over U, rhs, tol)
        c = ~w["isp"]; r = np.zeros(s.n); r[s.pos[w["m"][c]]] = f[c]; return r, float(f[w["isp"]].sum()), math.sqrt(float((f * f).sum()))
    def fam(s, name, w, arg=None):
        S = s.S; m = w["m"]; N = w["N"]; lam = S["lam"]; Om = S["Om"]; out = []
        dv = lambda th: range(1, int(N ** th) + 1, 2)
        if name == "I":
            for d in dv(arg): out.append(1.0 * (m % d == 0))
        elif name == "I3":       # Type I in the three windows p<N/3, central, p>2N/3
            p = w["p"]; win = [3 * p <= N, (3 * p > N) & (3 * p < 2 * N), 3 * p >= 2 * N]
            for d in dv(arg):
                for k in win: out.append(1.0 * (m % d == 0) * k)
        elif name == "T":
            for d in dv(arg): k = m % d == 0; f = np.zeros(len(m)); f[k] = lam[m[k] // d]; out.append(f)
        elif name == "TAU4":
            t = 1.0 * (S["tau"][m] % 4 == 2)
            for d in dv(arg or 0.0): out.append(t * (m % d == 0))
        elif name.startswith("CNT"):
            for kk in name[3:]:
                t = 1.0 * (Om[m] == int(kk))
                for d in dv(arg or 0.0): out.append(t * (m % d == 0))
        elif name == "RHO":
            for r in (S["r4"], S["r8"]):
                for cl in range(1, 16, 2): out.append(r[m] * (m % 16 == cl))
        elif name in ("II", "IIl"):
            R, lo, hi = arg; rng = np.random.default_rng(7); K = max(2, int(N ** lo))
            while K < N ** hi:
                ks = [k for k in range(K + 1, 2 * K + 1) if k % 2]
                for _ in range(R if name == "II" else 1):
                    a = rng.choice([-1.0, 1.0], 2 * K + 1) if name == "II" else lam[:2 * K + 1].astype(float)
                    b = rng.choice([-1.0, 1.0], N + 1) if name == "II" else lam[:N + 1].astype(float)
                    f = np.zeros(len(m))
                    for k in ks: j = m % k == 0; f[j] += a[k] * b[m[j] // k]
                    out.append(f)
                K *= 2
        return [s.row(w, f) for f in out if (f * f).sum() > 0]
    def solve(s, fixed, var=None, mode="cap", cap=None, obj=None, hard=None):
        n = s.n; A = np.array([r for r, _, _ in fixed]); b = np.array([v for _, v, _ in fixed]); t = np.array([v for _, _, v in fixed])
        blocks = [np.hstack([A, np.zeros((len(A), 1))]), np.hstack([-A, np.zeros((len(A), 1))])]; rhs = [b + t, -(b - t)]
        if var:
            A2 = np.array([r for r, _, _ in var]); b2 = np.array([v for _, v, _ in var]); t2 = np.array([v for _, _, v in var])[:, None]
            blocks += [np.hstack([A2, -t2]), np.hstack([-A2, -t2])]; rhs += [b2, -b2]
        if hard is not None:
            for g, h in hard: blocks.append(np.r_[g, 0.0][None, :]); rhs.append(np.array([h]))
        M = sp.csr_matrix(np.vstack(blocks)); rhs = np.concatenate(rhs)
        if mode == "cap":
            M = sp.vstack([M, sp.hstack([sp.identity(n, format="csr"), -sp.csr_matrix(np.ones((n, 1)))])]); rhs = np.r_[rhs, np.zeros(n)]
            cost = np.r_[np.zeros(n), 1.0]; bd = [(-1, None)] * n + [(0, None)]
        elif mode == "tau": cost = np.r_[np.zeros(n), 1.0]; bd = [(-1, cap)] * n + [(0, None)]
        else: cost = np.r_[obj, 0.0]; bd = [(-1, cap)] * n + [(0, 0)]
        r = linprog(cost, A_ub=M, b_ub=rhs, bounds=bd, method="highs")
        return (float(r.fun), r) if r.status == 0 else (None, r)
def leaves(s, w):                # g over w["m"] (all complements incl. primes), leaf: sum w g <= 0 ; returns {id:(g, M_real)}
    S = s.S; m = w["m"]; N = w["N"]; lam = S["lam"][m].astype(float); Om = S["Om"][m].astype(float); mf = S["mf"][m]
    cen = (3 * w["p"] > N) & (3 * w["p"] < 2 * N); s4 = 1.0 * (mf ** 4 > N); s5 = 1.0 * ((mf ** 5 > N) & cen); t = 0.5
    lay = -(t * t * (Om == 2) - t ** 3 * ((Om == 3) | (Om == 5)) - (-t) ** Om)
    return {"OL": (lam * s4, s4.sum()), "RLd": ((lam - 0.18) * s5, s5.sum()), "RC3": (((Om == 3) - 0.40) * s5, s5.sum()), "LAY": (lay * s5, s5.sum()),
            "C2h": (((Om == 2) - 0.5) * s4, s4.sum()), "WZS": (((Om == 3) - 0.49927925) * s4, s4.sum())}
def r3(v): return None if v is None else round(v, 4)
def main():
    mode = sys.argv[1]; N = int(sys.argv[2]); out = []; fn = os.path.join(HERE, "price.jsonl")
    def emit(d): d = dict(mode=mode, N=N, **d); out.append(d); print(json.dumps(d), flush=True)
    if mode == "fam":
        s = LP([N]); w = s.W[0]; I = s.fam("I", w, 0.5); TH = [0.0, 0.2, 0.3, 0.4]
        T = {th: (s.fam("T", w, th) if th > 0 else []) for th in TH}
        F = {"base": [], "I3": s.fam("I3", w, 0.5), "I.6": s.fam("I", w, 0.6)[len(I):], "I.7": s.fam("I", w, 0.7)[len(I):], "TAU4": s.fam("TAU4", w), "TAU4d.2": s.fam("TAU4", w, 0.2),
             "CNT2": s.fam("CNT2", w), "CNT3": s.fam("CNT3", w), "CNT23": s.fam("CNT23", w), "CNT2d.2": s.fam("CNT2", w, 0.2), "RHO": s.fam("RHO", w),
             "IIl": s.fam("IIl", w, (1, 0.2, 0.5)), "II4": s.fam("II", w, (4, 0.3, 0.5)), "II16": s.fam("II", w, (16, 0.3, 0.5)), "II64": s.fam("II", w, (64, 0.3, 0.5)),
             "II16lo": s.fam("II", w, (16, 0.1, 0.3)), "T.2": T[0.2], "T.3": T[0.3], "T.4": T[0.4], "T.5": s.fam("T", w, 0.5)}
        for name, f in F.items():
            B = {th: r3(s.solve(I + T[th] + f, mode="cap")[0]) for th in TH}
            ts = r3(s.solve(I, var=f, mode="tau", cap=1)[0]) if f else 0.0
            rel = (sum(t for _, _, t in f) / max(sum(t * t for _, _, t in f), 1)) if f else None
            emit(dict(fam=name, rows=len(f), Bstar=B, taustar=ts, rel_sqrt=r3(rel), delta=r3(ts * rel) if (f and ts is not None) else None))
    elif mode == "leaf":
        s = LP([N]); w = s.W[0]; base = sys.argv[3] if len(sys.argv) > 3 else "I"; I = s.fam(base, w, 0.5); c = ~w["isp"]; L = leaves(s, w)
        emit0 = emit; emit = lambda d: emit0(dict(base=base, **d))
        for th in [0.0, 0.2, 0.3, 0.4, 0.45]:
            D = I + (s.fam("T", w, th) if th > 0 else [])
            for cap in (1, None):
                for name, (g, M) in L.items():
                    o = np.zeros(s.n); o[s.pos[w["m"][c]]] = g[c]; v, _ = s.solve(D, mode="lin", cap=cap, obj=o)
                    fk = None if v is None else (v + g[c].sum()) / M; re = g.sum() / M
                    emit(dict(leaf=name, th2=th, cap=cap, fake_min=r3(fk), real=r3(re), gap=None if fk is None else r3(fk - re), sep=None if fk is None else bool(fk >= -1e-7)))
            # joint: RC3 & RLd, OL & C2h as hard rows, min cap
            for pair in (("RC3", "RLd"), ("OL",), ("RLd",), ("RC3",), ("WZS",), ("OL", "WZS")):
                hard = []
                for nm in pair:
                    g, M = L[nm]; o = np.zeros(s.n); o[s.pos[w["m"][c]]] = g[c]; hard.append((o, -float(g[c].sum())))
                emit(dict(hard="&".join(pair), th2=th, Bstar=r3(s.solve(D, mode="cap", hard=hard)[0])))
    elif mode == "fib":          # FI1998 (B) with C=1: rho(N') = sum_e |sum_{N'<n<=2N', en in A} mu(en) w(en)| / #A ; min over fake worlds vs real
        s = LP([N]); w = s.W[0]; m = w["m"]; c = ~w["isp"]; mu = s.S["lam"][m] * (s.S["Om"][m] == np.round(np.log2(np.maximum(s.S["tau"][m], 1))))  # mu(m): squarefree iff tau=2^Omega
        for th in (0.0, 0.3, 0.4):
            D = s.fam("I", w, 0.5) + (s.fam("T", w, th) if th > 0 else []); A = np.array([r for r, _, _ in D]); b = np.array([v for _, v, _ in D]); t = np.array([v for _, _, v in D])
            for a in (0.25, 0.35, 0.45):
                Np = int(N ** a); F = []; real = 0.0
                for e in range(3, N // Np + 1, 2):
                    k = (m % e == 0) & (m // e > Np) & (m // e <= 2 * Np)
                    if k.sum() < 2: continue
                    f = mu * k; real += abs(f.sum()); r = np.zeros(s.n); r[s.pos[m[c]]] = f[c]
                    if np.abs(r).sum() > 0: F.append(r)
                F = np.array(F); E = len(F); f0 = F.sum(1); n = s.n
                for cap in (1, None):
                    M = sp.vstack([sp.hstack([sp.csr_matrix(A), sp.csr_matrix((len(A), E))]), sp.hstack([sp.csr_matrix(-A), sp.csr_matrix((len(A), E))]),
                                   sp.hstack([sp.csr_matrix(F), -sp.identity(E)]), sp.hstack([sp.csr_matrix(-F), -sp.identity(E)])]).tocsr()
                    r = linprog(np.r_[np.zeros(n), np.ones(E)], A_ub=M, b_ub=np.concatenate([b + t, -(b - t), -f0, f0]), bounds=[(-1, cap)] * n + [(0, None)] * E, method="highs")
                    fk = float(r.fun) / len(m) if r.status == 0 else None
                    emit(dict(leaf="FIB", a=a, Np=Np, E=E, th2=th, cap=cap, fake_min=r3(fk), real=r3(real / len(m)), gap=None if fk is None else r3(fk - real / len(m))))
                Mc = sp.vstack([sp.hstack([sp.csr_matrix(A), sp.csr_matrix((len(A), E + 1))]), sp.hstack([sp.csr_matrix(-A), sp.csr_matrix((len(A), E + 1))]),
                                sp.hstack([sp.csr_matrix(F), -sp.identity(E), sp.csr_matrix((E, 1))]), sp.hstack([sp.csr_matrix(-F), -sp.identity(E), sp.csr_matrix((E, 1))]),
                                sp.hstack([sp.csr_matrix((1, n)), sp.csr_matrix(np.ones((1, E))), sp.csr_matrix((1, 1))]),
                                sp.hstack([sp.identity(n), sp.csr_matrix((n, E)), -sp.csr_matrix(np.ones((n, 1)))])]).tocsr()
                r = linprog(np.r_[np.zeros(n + E), 1.0], A_ub=Mc, b_ub=np.concatenate([b + t, -(b - t), -f0, f0, [real], np.zeros(n)]), bounds=[(-1, None)] * n + [(0, None)] * (E + 1), method="highs")
                emit(dict(hard="FIB<=real", a=a, Np=Np, th2=th, Bstar=r3(float(r.fun)) if r.status == 0 else None))
    elif mode == "combo":        # minimal-bottleneck cuts: subsets of the pool with no prime-free world; pi(X)=1-B0/B*(I(1/2)+X)
        import itertools
        s = LP([N]); w = s.W[0]; I = s.fam("I", w, 0.5); c = ~w["isp"]; L = leaves(s, w); B0 = s.solve(I, mode="cap")[0]
        pool = {"I3": s.fam("I3", w, 0.5), "I.6": s.fam("I", w, 0.6)[len(I):], "I.7": s.fam("I", w, 0.7)[len(I):], "CNT2": s.fam("CNT2", w), "CNT3": s.fam("CNT3", w), "CNT4": s.fam("CNT4", w),
                "RHO": s.fam("RHO", w), "IIl": s.fam("IIl", w, (1, 0.2, 0.5)), "II64": s.fam("II", w, (64, 0.3, 0.5)), "T.0": s.fam("T", w, 1e-9), "T.2": s.fam("T", w, 0.2), "T.3": s.fam("T", w, 0.3), "T.4": s.fam("T", w, 0.4), "TAU4": s.fam("TAU4", w)}
        hard = {}
        for nm in ("OL", "RLd", "RC3", "WZS"):
            g, M = L[nm]; o = np.zeros(s.n); o[s.pos[w["m"][c]]] = g[c]; hard[nm] = (o, -float(g[c].sum()))
        names = (sys.argv[3].split(",") if len(sys.argv) > 3 else list(pool) + list(hard)); kmax = int(sys.argv[4]) if len(sys.argv) > 4 else 3
        def B(X): return s.solve(I + [r for x in X if x in pool for r in pool[x]], mode="cap", hard=[hard[x] for x in X if x in hard] or None)[0]
        pi = {}; cutsF = []
        for x in names: b = B([x]); pi[x] = 1.0 if b is None else round(1 - B0 / b, 4)
        emit(dict(pi=pi, B0=r3(B0)))
        for k in range(2, kmax + 1):
            for X in itertools.combinations(names, k):
                if any(set(c0) <= set(X) for c0 in cutsF) or any(pi[x] == 1.0 for x in X): continue
                if sum(a.startswith("T.") for a in X) > 1 or sum(a.startswith("I.") for a in X) > 1 or ("II64" in X and k > 2): continue
                b = B(X)
                if b is None: cutsF.append(X); emit(dict(cut=list(X), bottleneck=max(pi[x] for x in X), sum=round(sum(pi[x] for x in X), 4)))
                elif k == 2: emit(dict(pair=list(X), Bstar=r3(b), pi_joint=round(1 - B0 / b, 4), pi_max=max(pi[x] for x in X)))
    elif mode == "fib2":         # FI cut inside the selector universe: (R) = I(th1), (B) = all dyadic N' in (N^lo, N^hi), C=1, each group sum_e|.| <= kappa*real
        s = LP([N]); w = s.W[0]; m = w["m"]; c = ~w["isp"]; n = s.n; mu = s.S["lam"][m] * (s.S["Om"][m] == np.round(np.log2(np.maximum(s.S["tau"][m], 1))))
        G = []; Np = int(N ** 0.30)
        while Np < N ** 0.5:
            F = []; real = 0.0
            for e in range(3, N // Np + 1, 2):
                k = (m % e == 0) & (m // e > Np) & (m // e <= 2 * Np)
                if k.sum() < 2: continue
                f = mu * k; real += abs(f.sum()); r = np.zeros(n); r[s.pos[m[c]]] = f[c]
                if np.abs(r).sum() > 0: F.append(r)
            G.append((np.array(F), real, Np)); Np *= 2
        E = sum(len(F) for F, _, _ in G)
        for t1 in (0.5, 0.7):
            D = s.fam("I", w, t1); A = sp.csr_matrix(np.array([r for r, _, _ in D])); b = np.array([v for _, v, _ in D]); t = np.array([v for _, _, v in D])
            for kappa in (None, 1.0, 0.5):
                blocks = [sp.hstack([A, sp.csr_matrix((A.shape[0], E + 1))]), sp.hstack([-A, sp.csr_matrix((A.shape[0], E + 1))])]; rhs = [b + t, -(b - t)]; off = 0
                if kappa:
                    for F, real, _ in G:
                        e = len(F); P = sp.lil_matrix((e, E + 1)); P[np.arange(e), off + np.arange(e)] = -1; P = P.tocsr(); f0 = F.sum(1)
                        blocks += [sp.hstack([sp.csr_matrix(F), P]), sp.hstack([sp.csr_matrix(-F), P])]; rhs += [-f0, f0]
                        g = np.zeros(n + E + 1); g[n + off:n + off + e] = 1; blocks.append(sp.csr_matrix(g)); rhs.append(np.array([kappa * real])); off += e
                blocks.append(sp.hstack([sp.identity(n), sp.csr_matrix((n, E)), -sp.csr_matrix(np.ones((n, 1)))])); rhs.append(np.zeros(n))
                r = linprog(np.r_[np.zeros(n + E), 1.0], A_ub=sp.vstack(blocks).tocsr(), b_ub=np.concatenate(rhs), bounds=[(-1, None)] * n + [(0, None)] * (E + 1), method="highs")
                emit(dict(fi=dict(th1=t1, kappa=kappa, scales=[g[2] for g in G], E=E), Bstar=r3(float(r.fun)) if r.status == 0 else None))
    elif mode == "phase":        # divergence boundary in (theta1, theta2)
        s = LP([N]); w = s.W[0]
        for t1 in (0.5, 0.6, 0.7, 0.8):
            I = s.fam("I", w, t1)
            for t2 in (0.1, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5):
                emit(dict(th1=t1, th2=t2, Bstar=r3(s.solve(I + s.fam("T", w, t2), mode="cap")[0])))
    elif mode == "share":        # one selector on m shared by several N
        sets = {"1": [N], "t2": [N, N - 2], "t4": [N - 2 * j for j in range(4)], "t8": [N - 2 * j for j in range(8)], "t16": [N - 2 * j for j in range(16)],
                "d2": [N, N // 2], "d3": [N, N // 2, N // 4], "d2t4": [N - 2 * j for j in range(4)] + [N // 2 - 2 * j for j in range(4)]}
        ok = [v for v in range(N, N - 400, -2) if v % 3 and v % 5 and v % 7]
        if len(sys.argv) > 3: sets = {"u4": ok[:4], "u8": ok[:8], "u16": ok[:16], "u32": ok[:32]}     # translates with no small odd prime factor (each alone feasible)
        for name, Ns in sets.items():
            ind = []
            for th in (0.0, 0.3):
                s = LP(Ns); D = []; single = []
                for w in s.W:
                    Dw = s.fam("I", w, 0.5) + (s.fam("T", w, th) if th > 0 else []); D += Dw
                    if name != "1": single.append(LP([w["N"]]))
                B = r3(s.solve(D, mode="cap")[0])
                if single:
                    for q in single: q0 = q.W[0]; ind.append((th, r3(q.solve(q.fam("I", q0, 0.5) + (q.fam("T", q0, th) if th > 0 else []), mode="cap")[0])))
                emit(dict(set=name, Ns=Ns, th2=th, cols=s.n, rows=len(D), Bstar_joint=B, Bstar_each=[b for t, b in ind if t == th]))
    elif mode == "dual":
        s = LP([N]); w = s.W[0]; I = s.fam("I", w, 0.5); mu = np.zeros(N + 1); mu[1] = 1
        for i in range(1, N + 1): mu[2 * i::i] -= mu[i]
        for th in [float(v) for v in sys.argv[3].split(",")]:
            T = s.fam("T", w, th); v, r = s.solve(I + T, mode="cap")
            if v is None: emit(dict(th2=th, Bstar=None)); continue
            y = r.ineqlin.marginals; k = len(I) + len(T); y = y[k:2 * k] - y[:k]     # signed multiplier per datum (lower minus upper)
            yI = y[:len(I)]; yT = y[len(I):]; dI = np.arange(1, 2 * len(I), 2); dT = np.arange(1, 2 * len(T), 2); tT = np.array([t for _, _, t in T]); tI = np.array([t for _, _, t in I])
            def cc(a, b): return r3(float(np.corrcoef(a, b)[0, 1])) if a.std() > 0 and b.std() > 0 else None
            D2 = N ** th
            emit(dict(th2=th, Bstar=r3(v), nI=int((yI != 0).sum()), nT=int((yT != 0).sum()), l1_I=r3(float(np.abs(yI * tI).sum())), l1_T=r3(float(np.abs(yT * tT).sum())),
                      corr_T_mu=cc(yT, mu[dT]), corr_lamT_mu=cc(yT * s.S["lam"][dT], mu[dT]), corr_lamT_mulog=cc(yT * s.S["lam"][dT], mu[dT] * np.log(D2 / dT + 1e-9)), corr_T_mulog=cc(yT, mu[dT] * np.log(D2 / dT + 1e-9)), corr_I_mu=cc(yI, mu[dI]), corr_I_mulog=cc(yI, mu[dI] * np.log(N ** .5 / dI)),
                      top_T=[[int(dT[i]), r3(float(yT[i]))] for i in np.argsort(-np.abs(yT))[:12]], top_I=[[int(dI[i]), r3(float(yI[i]))] for i in np.argsort(-np.abs(yI))[:12]],
                      T_mass_above_half=r3(float(np.abs(yT[dT > D2 / 2]).sum() / max(np.abs(yT).sum(), 1e-12)))))
    open(fn, "a").write("".join(json.dumps(r) + "\n" for r in out))
main()
