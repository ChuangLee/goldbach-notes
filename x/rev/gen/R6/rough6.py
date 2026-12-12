# x/rev/gen/R6/rough6.py -- rough-support leaves under the corrected tolerance model (c6.W6.base: window Type-I rows carry their own budgets).
#   mlb  : finite shadow of MLB: rho_S(u)=min fake rough mass / real rough mass with Type-I rows to N^th1 in the EH mean (G1 per row, sum<=eps*M), th1 in .5,.55,.6,.65;
#          thresholds thr(kappa,u)=2*kappa*J(u)*P_S/M_S (kappa=1 truth, 2 parity limit, K/2 [dep preprint: Wang-Zhu-Song], 4 T11); cut {OL4,MLB} dead iff rho>thr
#   fix  : cells of R5 that used I+I3 under one shared budget, recomputed: rho(central+I3), base I+I3+T(th2), axis u=5, {RC3,RLd}, {OL,WZS}
#   delta: parity leaf as a function of delta: delta_max(u,th2)=max over worlds (I+T(th2)) of L_S/M_S (bisection on max(L-delta M)>0)
# RUN: tools/run-limited.sh -m 3 python3 x/rev/gen/R6/rough6.py N mode [eps,..] [u,..]     N=16384: <0.5 GB, 0.5 s/LP; N=65536: <1.5 GB, ~1 min/LP
import sys, os, json, math, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from c6 import W6, r3, H
import importlib.util as _iu
N = int(sys.argv[1]); mode = sys.argv[2]; EPS = [float(v) for v in sys.argv[3].split(",")] if len(sys.argv) > 3 else [0.1, 0.03]; US = [float(v) for v in sys.argv[4].split(",")] if len(sys.argv) > 4 else [3.5, 4.0, 4.5, 5.0]
q = W6(N); out = []; isp = q.w["isp"]
def emit(d): d = dict(mode=mode, N=N, **d); out.append(d); print(json.dumps(d), flush=True)
def J(u, K=600):
    th = 1 / u
    if th >= 1 / 3: return 0.0
    t1 = np.linspace(th, 1 / 3, K + 1); t1 = (t1[1:] + t1[:-1]) / 2; tot = 0.0
    for a in t1:
        hi = (1 - a) / 2
        if hi <= a: continue
        t2 = np.linspace(a, hi, K + 1); t2 = (t2[1:] + t2[:-1]) / 2; tot += ((1 / (a * t2 * (1 - a - t2))).sum() * (hi - a) / K) * (1 / 3 - th) / K
    return tot
KAP = {"1": 1.0, "2": 2.0, "K/2": 6.78273257 / 2, "4": 4.0}
cen = (3 * q.p > N) & (3 * q.p < 2 * N); cenA = (3 * q.pA > N) & (3 * q.pA < 2 * N); allc = np.ones(len(q.mc), bool); allA = np.ones(q.npc, bool)
def sup(u, win): return ((q.mf ** u > N) & (cen if win else allc)), ((q.mfA ** u > N) & (cenA if win else allA))
if mode == "mlb":
    for u in US:
        Ju = J(u)
        for win in (False, True):
            S, SA = sup(u, win); M = int(SA.sum()); P = int((SA & isp).sum()); g = q.vec(1.0 * S)
            d = dict(u=u, win="central+I3" if win else "all", M=M, P=P, J=r3(Ju), thr={k: r3(2 * v * Ju * P / M) for k, v in KAP.items()}, rho={})
            for th1 in (0.5, 0.55, 0.6, 0.65):
                for eps in [None] + EPS:
                    if eps is None and th1 > 0.5: continue
                    r = q.solve(q.base(eps, th1, win), obj="lin", lin=g); d["rho"]["%g|%s" % (th1, "G1" if eps is None else "BV%g" % eps)] = None if r is None else r3((r["val"] + S.sum()) / M)
            emit(d)
elif mode == "mlbeps":      # rho_S(u=4, all) on the grid eps x th1: which of the two knobs moves the finite shadow
    S, SA = sup(4.0, False); M = int(SA.sum()); P = int((SA & isp).sum()); g = q.vec(1.0 * S); Ju = J(4.0); tab = {}
    for th1 in (0.5, 0.55, 0.6, 0.65, 0.7):
        for eps in EPS:
            r = q.solve(q.base(eps, th1), obj="lin", lin=g); tab["%g|%g" % (th1, eps)] = None if r is None else r3((r["val"] + S.sum()) / M)
    emit(dict(cell="rho_S(u=4,all) by th1|eps", thr={k: r3(2 * v * Ju * P / M) for k, v in KAP.items()}, rho=tab))
elif mode == "fix":
    L0 = q.s; w = q.w
    import c6 as _c
    lv = __import__("c5").leaves(L0, w); hard = {nm: (q.vec(g[q.c]), -float(g[q.c].sum())) for nm, (g, M) in lv.items()}
    for eps in [None] + EPS:
        tg = "G1" if eps is None else "BV%g" % eps; g3 = q.base(eps, 0.5, True); g1 = q.base(eps)
        B = {}
        for th in (0.0, 0.1, 0.2, 0.3, 0.4):
            r = q.solve(g3, fixed=q.T(th)); B[str(th)] = None if r is None else r3(r["val"])
        emit(dict(cell="base I+I3+T(th2)", tol=tg, Bstar=B))
        cuts = {}
        for nm, hs, gg in (("RC3,RLd|I+I3", ("RC3", "RLd"), g3), ("RC3,RLd|I", ("RC3", "RLd"), g1), ("RC3|I+I3", ("RC3",), g3), ("RLd|I+I3", ("RLd",), g3), ("OL,WZS|I", ("OL", "WZS"), g1), ("OL,WZS|I+I3", ("OL", "WZS"), g3), ("OL|I+I3", ("OL",), g3)):
            r = q.solve(gg, hard=[hard[h] for h in hs]); cuts[nm] = None if r is None else r3(r["val"])
        emit(dict(cell="hard cuts", tol=tg, Bstar=cuts))
        if eps is not None:
            S, SA = sup(5.0, True); M = int(SA.sum())
            for c in (0.40, 0.3, 0.2):
                dl = 1 - 2 * c; v = {}
                for th in (0.0, 0.2, 0.3, 0.4):
                    gg = q.vec(((q.Om == 3) - c) * S); r = q.solve(g3, fixed=q.T(th), hard=[(gg, -float((((q.Om == 3) - c) * S).sum()))], obj="lin", lin=-q.vec((q.lam - dl) * S))
                    v[str(th)] = None if r is None else r3((-r["val"] + float(((q.lam - dl) * S).sum())) / M)
                emit(dict(cell="axis u=5 central+I3: max (L-(1-2c)M)/M_real | I+I3+T(th2), W3<=cM", tol=tg, c=c, val=v))
elif mode == "delta":
    for eps in EPS[:1]:
        g = q.base(eps); tab = {}
        for u in US:
            S, SA = sup(u, False); Sf = float(S.sum()); row = {}
            for th in (0.0, 0.2, 0.3, 0.4, 0.45):
                if q.solve(g, fixed=q.T(th)) is None: row[str(th)] = None; continue
                lo, hi = -1.0, 1.0
                for _ in range(9):
                    dl = (lo + hi) / 2; r = q.solve(g, fixed=q.T(th), obj="lin", lin=-q.vec((q.lam - dl) * S)); v = -r["val"] + float(((q.lam - dl) * S).sum())
                    if v > 1e-7: lo = dl
                    else: hi = dl
                row[str(th)] = r3(lo)
            tab[str(u)] = row; emit(dict(cell="delta_max(u,th2)", eps=eps, u=u, real=r3(float(q.lamA[SA].sum()) / SA.sum()), delta_max=row))
open(H + "/rough6.jsonl", "a").write("".join(json.dumps(r) + "\n" for r in out))
