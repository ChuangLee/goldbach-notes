# x/rev/gen/R5/c5.py -- BV-class LP with primal/dual extraction (loads R3 LP through R4/common.py)
import os, sys, math, json, numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.normpath(os.path.join(H, "..", "R4")))
import importlib.util as _iu
_sp = _iu.spec_from_file_location("r4common", os.path.join(H, "..", "R4", "common.py")); _m = _iu.module_from_spec(_sp); _sp.loader.exec_module(_m); LP = _m.LP; leaves = _m.leaves; lib = _m.lib
r3 = lambda v: None if v is None else round(float(v), 4)
class W5:
    def __init__(s, N):
        s.N = N; s.s = LP([N]); s.w = s.s.W[0]; w = s.w; s.n = s.s.n; s.c = ~w["isp"]; s.m = w["m"]; s.mc = s.m[s.c]; s.col = s.s.pos[s.mc]; s.npc = len(s.m); s.npr = int(w["isp"].sum())
        s.G1 = math.sqrt(N) * math.log(N) / (8 * math.pi); S = s.s.S; s.Om = S["Om"][s.mc].astype(int); s.mf = S["mf"][s.mc]; s.lam = S["lam"][s.mc].astype(float); s.p = w["p"][s.c]
        s.OmA = S["Om"][s.m].astype(int); s.mfA = S["mf"][s.m]; s.lamA = S["lam"][s.m].astype(float); s.pA = w["p"]
        s.I5 = s.s.fam("I", w, 0.5); s.dI = list(range(1, int(N ** 0.5) + 1, 2)); s._T = {}
    def T(s, th):
        if th <= 0: return []
        if th not in s._T: s._T[th] = s.s.fam("T", s.w, th)
        return s._T[th]
    def vec(s, g):               # g over composite complements (len mc) -> row over U
        o = np.zeros(s.n); o[s.col] = g; return o
    def solve(s, Irows, eps=None, fixed=(), scaled=(), hard=(), obj="cap", capmax=None, lin=None, per=None):
        # variables: x(n) | E(nI) | t | sig ;  eps=None: G1 per row only
        n = s.n; A = np.array([r for r, _, _ in Irows]); b = np.array([v for _, v, _ in Irows]); E = len(A); Z = lambda r, k: sp.csr_matrix((r, k)); per = s.G1 if per is None else per
        B = [sp.hstack([sp.csr_matrix(A), -sp.identity(E), Z(E, 2)]), sp.hstack([sp.csr_matrix(-A), -sp.identity(E), Z(E, 2)])]; rhs = [b, -b]; tag = [("I+", E), ("I-", E)]
        if eps is not None: B.append(sp.hstack([Z(1, n), sp.csr_matrix(np.ones((1, E))), Z(1, 2)])); rhs.append([eps * s.npc]); tag.append(("bv", 1))
        if len(fixed):
            A2 = np.array([r for r, _, _ in fixed]); b2 = np.array([v for _, v, _ in fixed]); t2 = np.array([v for _, _, v in fixed]); k = len(A2)
            B += [sp.hstack([sp.csr_matrix(A2), Z(k, E + 2)]), sp.hstack([sp.csr_matrix(-A2), Z(k, E + 2)])]; rhs += [b2 + t2, -(b2 - t2)]; tag += [("F+", k), ("F-", k)]
        if len(scaled):
            A3 = np.array([r for r, _, _ in scaled]); b3 = np.array([v for _, v, _ in scaled]); t3 = np.array([v for _, _, v in scaled])[:, None]; k = len(A3)
            B += [sp.hstack([sp.csr_matrix(A3), Z(k, E + 1), sp.csr_matrix(-t3)]), sp.hstack([sp.csr_matrix(-A3), Z(k, E + 1), sp.csr_matrix(-t3)])]; rhs += [b3, -b3]; tag += [("S+", k), ("S-", k)]
        for g, h in hard: B.append(sp.hstack([sp.csr_matrix(g[None, :]), Z(1, E + 2)])); rhs.append([h]); tag.append(("H", 1))
        B.append(sp.hstack([sp.identity(n), Z(n, E), -sp.csr_matrix(np.ones((n, 1))), Z(n, 1)])); rhs.append(np.zeros(n)); tag.append(("cap", n))
        cost = np.zeros(n + E + 2); bt = (0, capmax); bs = (1, 1)
        if obj == "cap": cost[n + E] = 1
        elif obj == "sig": cost[n + E + 1] = 1; bs = (0, None)
        else: cost[:n] = lin
        r = linprog(cost, A_ub=sp.vstack(B).tocsr(), b_ub=np.concatenate([np.asarray(v, float) for v in rhs]), bounds=[(-1, None)] * n + [(0, per)] * E + [bt, bs], method="highs")
        if r.status != 0: return None
        mg = r.ineqlin.marginals; du = {}; i = 0
        for nm, k in tag: du.setdefault(nm, []).append(mg[i:i + k]); i += k
        return dict(val=float(r.fun), x=r.x[:n], E=r.x[n:n + E], cap=float(r.x[n + E]), sig=float(r.x[n + E + 1]), du=du)
    def profile(s, x, ths=(0.25, 0.45)):        # where the deviation mass x sits: by Omega x smallest-factor band, in units of the prime count
        lg = np.log(s.mf) / math.log(s.N); xc = x[s.col]; out = {}
        edges = [0, 0.1, 0.2, 0.25, 1 / 3, 0.4, 0.45, 0.5001]
        for o in range(2, 8):
            k = s.Om == o
            if not k.any(): continue
            out[str(o)] = dict(cnt=int(k.sum()), share=r3(xc[k].sum() / s.npr), by_pmin=[r3(xc[k & (lg > a) & (lg <= b)].sum() / s.npr) for a, b in zip(edges[:-1], edges[1:])])
        out["edges"] = [round(e, 3) for e in edges]
        out["pos8"] = [r3(xc[(s.mc >= s.N * i / 8) & (s.mc < s.N * (i + 1) / 8)].sum() / max(1, int(((s.m >= s.N * i / 8) & (s.m < s.N * (i + 1) / 8) & s.w["isp"]).sum()))) for i in range(8)]   # refill ratio per position octave (1 = prime mass of that octave replaced in place)
        for q in (3, 5, 7):
            out["mod%d" % q] = [[r3(xc[s.mc % q == a].sum() / s.npr) for a in range(q)], [r3(((s.m % q == a) & s.w["isp"]).sum() / s.npr) for a in range(q)]]   # [x-mass share by class, prime share by class]
        out["zero"] = r3((xc < -1 + 1e-7).mean()); out["l2"] = r3(math.sqrt((xc ** 2).mean()))
        return out
