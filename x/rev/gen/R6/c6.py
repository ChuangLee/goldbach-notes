# x/rev/gen/R6/c6.py -- LP on the prime-free selector polytope with separate mean budgets per row group (fix of the R5 tolerance model:
#   window Type-I rows no longer share the BV budget of the plain Type-I rows) + ledger leaves as LP constraints + cell-constant worlds (programs).
#   variables: x(n) [or y(cells) with x=C y] | one slack per mean-group row | t (cap) | sig
#   group = (rows, budget, per): |row.x - b| <= e_i, 0<=e_i<=per, sum e_i <= budget
import os, sys, math, json, numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.normpath(os.path.join(H, "..", "R5")))
from c5 import W5, r3
import importlib.util as _iu
_sp = _iu.spec_from_file_location("cellw", os.path.normpath(os.path.join(H, "..", "..", "pred", "worlds", "cell.py"))); cellw = _iu.module_from_spec(_sp); _sp.loader.exec_module(cellw)
class W6(W5):
    def Ifam(s, th):
        if th == 0.5: return s.I5
        k = "I%g" % th
        if k not in s._T: s._T[k] = s.s.fam("I", s.w, th)
        return s._T[k]
    def I3(s):
        if "I3" not in s._T: s._T["I3"] = s.s.fam("I3", s.w, 0.5)
        return s._T["I3"]
    def base(s, eps, th1=0.5, win=False):          # default data: Type-I to N^th1 in G1+BV(eps) [+ three windows with their own budgets]
        g = [(s.Ifam(th1), None if eps is None else eps * s.npc, s.G1)]
        if win:
            R = s.I3(); p = s.pA; N = s.N; cnt = [int((3 * p <= N).sum()), int(((3 * p > N) & (3 * p < 2 * N)).sum()), int((3 * p >= 2 * N).sum())]
            for j in range(3): g.append((R[j::3], None if eps is None else eps * cnt[j], s.G1 / math.sqrt(3)))
        return g
    def rowA(s, fA, tol):                           # fA over all complements: datum sum_comp x f = sum_prime f
        return (s.vec(fA[s.c]), float(fA[s.w["isp"]].sum()), tol)
    def cells(s, G=10):
        mf = s.s.S["mf"]; ks = [cellw.key(v, mf, s.N, G) for v in s.mc]; names = sorted(set(ks)); ix = {k: i for i, k in enumerate(names)}
        C = sp.csr_matrix((np.ones(len(ks)), (s.col, [ix[k] for k in ks])), shape=(s.n, len(names))); return C, names
    def solve(s, groups, fixed=(), scaled=(), hard=(), obj="cap", capmax=None, lin=None, C=None):
        n = s.n; nv = n if C is None else C.shape[1]; tr = (lambda A: sp.csr_matrix(A)) if C is None else (lambda A: sp.csr_matrix(sp.csr_matrix(A) @ C))
        E = sum(len(g[0]) for g in groups); Z = lambda r, k: sp.csr_matrix((r, k)); B = []; rhs = []; tag = []; off = 0; ub = []
        for rows, bud, per in groups:
            A = np.array([r for r, _, _ in rows]); b = np.array([v for _, v, _ in rows]); k = len(A); At = tr(A)
            Sel = sp.csr_matrix((np.ones(k), (np.arange(k), off + np.arange(k))), shape=(k, E))
            B += [sp.hstack([At, -Sel, Z(k, 2)]), sp.hstack([-At, -Sel, Z(k, 2)])]; rhs += [b, -b]; tag += [("G+", k), ("G-", k)]
            if bud is not None: B.append(sp.hstack([Z(1, nv), sp.csr_matrix(Sel.sum(0)), Z(1, 2)])); rhs.append([bud]); tag.append(("bud", 1))
            ub += [per] * k; off += k
        if len(fixed):
            A2 = np.array([r for r, _, _ in fixed]); b2 = np.array([v for _, v, _ in fixed]); t2 = np.array([v for _, _, v in fixed]); k = len(A2); At = tr(A2)
            B += [sp.hstack([At, Z(k, E + 2)]), sp.hstack([-At, Z(k, E + 2)])]; rhs += [b2 + t2, -(b2 - t2)]; tag += [("F+", k), ("F-", k)]
        if len(scaled):
            A3 = np.array([r for r, _, _ in scaled]); b3 = np.array([v for _, v, _ in scaled]); t3 = np.array([v for _, _, v in scaled])[:, None]; k = len(A3); At = tr(A3)
            B += [sp.hstack([At, Z(k, E + 1), sp.csr_matrix(-t3)]), sp.hstack([-At, Z(k, E + 1), sp.csr_matrix(-t3)])]; rhs += [b3, -b3]; tag += [("S+", k), ("S-", k)]
        for g, h in hard: B.append(sp.hstack([tr(g[None, :]), Z(1, E + 2)])); rhs.append([h]); tag.append(("H", 1))
        B.append(sp.hstack([sp.identity(nv), Z(nv, E), -sp.csr_matrix(np.ones((nv, 1))), Z(nv, 1)])); rhs.append(np.zeros(nv)); tag.append(("cap", nv))
        cost = np.zeros(nv + E + 2); bt = (0, capmax); bs = (1, 1)
        if obj == "cap": cost[nv + E] = 1
        elif obj == "sig": cost[nv + E + 1] = 1; bs = (0, None)
        else: cost[:nv] = lin if C is None else np.asarray(lin) @ C
        r = linprog(cost, A_ub=sp.vstack(B).tocsr(), b_ub=np.concatenate([np.asarray(v, float) for v in rhs]), bounds=[(-1, None)] * nv + [(0, p) for p in ub] + [bt, bs], method="highs")
        if r.status != 0: return None
        mg = r.ineqlin.marginals; du = {}; i = 0
        for nm, k in tag: du.setdefault(nm, []).append(mg[i:i + k]); i += k
        y = r.x[:nv]; x = y if C is None else C @ y
        return dict(val=float(r.fun), x=x, y=y, E=r.x[nv:nv + E], cap=float(x.max()), sig=float(r.x[nv + E + 1]), du=du)
    # ---- ledger leaves (finite shadows) : name -> dict(kind, rows) ; kind in fixed | hard | group
    def leaves(s, eps, u=4.0, m_lb=1.0, c3=0.49927925, th5=0.35):
        N = s.N; P = s.npr; isp = s.w["isp"]; lamA = s.lamA; OmA = s.OmA; odd = [o for o in range(3, 12, 2) if (OmA == o).any()]
        T5 = s.T(0.5); dT = s.dI; sqf = lambda d: all(d % (q * q) for q in range(3, int(d ** .5) + 1, 2))
        S = (s.mf ** u > N); SA = (s.mfA ** u > N); f635 = 1.0 * (OmA == 6) - 1.0 * (OmA == 3) - 1.0 * (OmA == 5)
        W3c = int((s.Om == 3).sum()); L = {}
        L["HLmu"] = ("group", [(T5, eps * s.npc, None)])                                   # T rows to N^.5 in mean (EH_mu shadow)
        L["TSF"] = ("fixed", [T5[i] for i, d in enumerate(dT) if sqf(d)])                 # squarefree T rows, each at sqrt
        L["T1P"] = ("fixed", [s.rowA(lamA, 0.5 * P)])                                            # kappa=.5 (hole world sits exactly at kappa=1)
        L["ODDc"] = ("fixed", [s.rowA(1.0 * (OmA == o), 0.1 * P) for o in odd])
        L["T1s"] = ("fixed", [T5[0]])
        L["W635"] = ("fixed", [s.rowA(f635, math.sqrt(float((f635 ** 2).sum())))])
        L["CN3s"] = ("fixed", [s.rowA(1.0 * (OmA == 3), 0.1 * W3c)])
        L["T5q"] = ("fixed", s.T(th5))
        L["OL4"] = ("hard", [(s.vec(s.lam * S), -float((s.lam * S).sum()))])
        L["WZ3"] = ("hard", [(s.vec(1.0 * ((s.Om == 3) & S)), c3 * P - float(((s.Om == 3) & S).sum()))])
        L["MLB"] = ("hard", [(-s.vec(1.0 * S), float(S.sum()) - m_lb * P)])
        return L
    def run(s, groups, L, names, **kw):
        fixed = []; hard = []; g = list(groups)
        for nm in names:
            k, rows = L[nm]
            if k == "fixed": fixed += rows
            elif k == "hard": hard += rows
            else: g += rows
        return s.solve(g, fixed=fixed, hard=hard, **kw)
    def resid(s, L, x):                              # per leaf: worst residual in units of its tolerance (<=1 holds); hard: slack/|P| (<=0 holds)
        out = {}
        for nm, (k, rows) in L.items():
            if k == "fixed": out[nm] = r3(max(abs(float(r @ x) - b) / t for r, b, t in rows))
            elif k == "hard": out[nm] = r3(max((float(g @ x) - h) / s.npr for g, h in rows) + 0.0)
            else:
                rr, bud, _ = rows[0]; out[nm] = r3(sum(abs(float(r @ x) - b) for r, b, _ in rr) / bud)
        return out
    def holds(s, L, x): return {nm: bool(v <= (1 + 1e-6 if L[nm][0] != "hard" else 1e-9)) for nm, v in s.resid(L, x).items()}
