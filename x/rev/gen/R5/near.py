# x/rev/gen/R5/near.py -- the four theorem-tolerance cuts as roots: anatomy of their near-miss fake worlds (LP primal + dual), tolerance class G1+BV(eps).
#   t5   : {T(.5)}        th2 scan; world at th2=.45; residual of top-band T rows; min-sigma relaxation + binding rows; sub-families of T rows
#   c3   : {CNT3,T(.3)}   th2 x CNT3-tolerance scan; world of I+T(.3); min-sigma on T rows with CNT3 pinned; binding d
#   rough: {OL,WZS},{RC3,RLd}: ledger P_S=(M_S-L_S)/2-W_odd>=3 ; min rough mass rho_S(u) (I-data alone), anatomy of the S-vacating world; max (L-delta M) under T(th2)
# RUN: tools/run-limited.sh -m 3 python3 x/rev/gen/R5/near.py N t5|c3|rough [eps]      memory: dense rows x cols as gen/R3/price.py (N=65536 < 0.6 GB)
import sys, os, json, math, numpy as np
from c5 import W5, r3, H
N = int(sys.argv[1]); mode = sys.argv[2]; EPS = [float(v) for v in sys.argv[3].split(",")] if len(sys.argv) > 3 else [0.1, 0.03]; q = W5(N); out = []
def emit(d): d = dict(mode=mode, N=N, **d); out.append(d); print(json.dumps(d), flush=True)
def fact(d):
    f = []; x = d; p = 3
    while x > 1 and p * p <= x:
        while x % p == 0: f.append(p); x //= p
        p += 2
    if x > 1: f.append(x)
    return f
def ledger():
    isp = q.w["isp"]; return dict(P=int(isp.sum()), M=q.npc, L=int(q.lamA.sum()), W={str(o): int((q.OmA == o).sum()) for o in range(1, 9) if (q.OmA == o).any()})
if mode == "t5":
    emit(dict(ledger=ledger(), G1=r3(q.G1), sqrtN=int(N ** .5), band=[int(N ** .45), int(N ** .5)]))
    ths = [0.3, 0.4, 0.42, 0.44, 0.45, 0.46, 0.48, 0.5]; ALIVE = {}
    for eps in EPS:
        B = {}
        for th in ths:
            r = q.solve(q.I5, eps, fixed=q.T(th)); B[str(th)] = None if r is None else r3(r["val"])
        emit(dict(scan="T", eps=eps, Bstar=B)); ALIVE[eps] = max(th for th in ths if B[str(th)] is not None)
    T5 = q.T(0.5); dT = q.dI
    for eps in EPS:
        tha = ALIVE[eps]; lo = N ** tha        # last alive level: the world there is the near-miss; top band = (N^tha, N^.5]
        low = [T5[i] for i, d in enumerate(dT) if d <= lo]; top = [(d, T5[i]) for i, d in enumerate(dT) if d > lo]
        r = q.solve(q.I5, eps, fixed=low)
        if r is None: emit(dict(world="T(tha)", tha=tha, eps=eps, dead=True)); continue
        x = r["x"]; res = [[d, r3((float(row[0] @ x) - row[1]) / row[2])] for d, row in top]
        duT = r["du"]["F+"][0] - r["du"]["F-"][0]; act = sorted([[d, r3(v)] for d, v in zip([d for d in dT if d <= lo], duT) if abs(v) > 1e-9], key=lambda z: -abs(z[1]))
        duI = r["du"]["I+"][0] - r["du"]["I-"][0]
        emit(dict(world="T(tha)", tha=tha, eps=eps, cap=r3(r["val"]), profile=q.profile(x), top_res_sigma=res, n_viol=sum(abs(v) > 1 for _, v in res), max_viol=r3(max(abs(v) for _, v in res)),
                  I_used=r3(r["E"].sum() / q.npc), I_rows_at_G1=int((r["E"] > q.G1 - 1e-6).sum()), dual_T_top=act[:12], dual_T_n=len(act), dual_I_n=int((np.abs(duI) > 1e-9).sum()), dual_bv=r3(r["du"]["bv"][0][0]) if "bv" in r["du"] else None))
        capm = 2 * r["val"]
        for cm in (capm, None):
            r2 = q.solve(q.I5, eps, fixed=low, scaled=[row for _, row in top], obj="sig", capmax=cm)
            if r2 is None: emit(dict(relax="top-band sigma", eps=eps, capmax=r3(cm), dead=True)); continue
            du = r2["du"]["S+"][0] - r2["du"]["S-"][0]; bind = sorted([[d, r3(v), fact(d)] for (d, _), v in zip(top, du) if abs(v) > 1e-9], key=lambda z: -abs(z[1]))
            emit(dict(relax="top-band sigma", eps=eps, capmax=r3(cm), sigma=r3(r2["val"]), binding=bind, n_bind=len(bind), n_top=len(top), profile=q.profile(r2["x"]) if cm is None else None))
            if cm is None and bind:        # keep only the binding rows: still dead?
                keep = {d for d, _, _ in bind}; r3_ = q.solve(q.I5, eps, fixed=low + [row for d, row in top if d in keep]); emit(dict(sub="T(tha)+binding", eps=eps, rows=len(keep), Bstar=None if r3_ is None else r3(r3_["val"])))
        # sub-families of the T rows
        isprime = lambda d: d > 1 and len(fact(d)) == 1
        subs = {"prime d + 1": lambda d: d == 1 or isprime(d), "composite d + 1": lambda d: d == 1 or not isprime(d), "d>N^.4": lambda d: d > N ** .4, "d>N^.3": lambda d: d > N ** .3, "d<=N^.3 or d>N^tha": lambda d: d <= N ** .3 or d > lo,
                "d=1 or d>N^tha": lambda d: d == 1 or d > lo, "squarefree d": lambda d: len(set(fact(d))) == len(fact(d)), "d in (N^.25,N^.5]": lambda d: d > N ** .25, "d prime >N^.25": lambda d: isprime(d) and d > N ** .25}
        for nm, f in subs.items():
            rows = [T5[i] for i, d in enumerate(dT) if f(d)]; r4 = q.solve(q.I5, eps, fixed=rows); emit(dict(sub=nm, eps=eps, rows=len(rows), Bstar=None if r4 is None else r3(r4["val"])))
elif mode == "c3":
    C3 = q.s.fam("CNT3", q.w); (rw, b3, t3) = C3[0]; emit(dict(ledger=ledger(), CNT3=dict(real_on_prime_side=r3(b3), sqrt_tol=r3(t3), W3_comp=int((q.Om == 3).sum()))))
    rel = lambda e: [(rw, b3, e * (q.Om == 3).sum())]
    tols = {"sqrt": C3, "3%": rel(.03), "10%": rel(.1), "30%": rel(.3)}; ths = [0.0, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35]
    for eps in EPS:
        for tn, cr in tols.items():
            B = {}
            for th in ths:
                r = q.solve(q.I5, eps, fixed=q.T(th) + cr); B[str(th)] = None if r is None else r3(r["val"])
            emit(dict(scan="CNT3@%s+T" % tn, eps=eps, Bstar=B))
        r = q.solve(q.I5, eps, fixed=q.T(0.3))
        if r is not None:
            x = r["x"]; emit(dict(world="T.3", eps=eps, cap=r3(r["val"]), profile=q.profile(x), cnt3_dev_rel=r3(float(rw @ x) / (q.Om == 3).sum()), cnt3_dev_sigma=r3((float(rw @ x) - b3) / t3)))
        T3 = q.T(0.3); dT = [d for d in q.dI if d <= N ** 0.3]
        for tn in ("sqrt", "10%"):
            r2 = q.solve(q.I5, eps, fixed=tols[tn], scaled=T3, obj="sig")
            if r2 is None: emit(dict(relax="T.3 sigma|CNT3@" + tn, eps=eps, dead=True)); continue
            du = r2["du"]["S+"][0] - r2["du"]["S-"][0]; bind = sorted([[d, r3(v), fact(d)] for d, v in zip(dT, du) if abs(v) > 1e-9], key=lambda z: -abs(z[1]))
            emit(dict(relax="T.3 sigma|CNT3@" + tn, eps=eps, sigma=r3(r2["val"]), cap=r3(r2["cap"]), binding=bind[:20], n_bind=len(bind), n_rows=len(T3), profile=q.profile(r2["x"])))
            if bind:
                keep = {d for d, _, _ in bind}; r4 = q.solve(q.I5, eps, fixed=tols[tn] + [T3[i] for i, d in enumerate(dT) if d in keep]); emit(dict(sub="CNT3@%s+binding T" % tn, eps=eps, rows=len(keep), Bstar=None if r4 is None else r3(r4["val"])))
        # alive neighbour with CNT3 pinned: where the prime mass goes
        for th in (0.15, 0.2, 0.25):
            r = q.solve(q.I5, eps, fixed=q.T(th) + tols["10%"])
            if r is not None: emit(dict(world="CNT3@10%%+T%g" % th, eps=eps, cap=r3(r["val"]), profile=q.profile(r["x"])))
elif mode == "rough":
    cen = (3 * q.p > N) & (3 * q.p < 2 * N); cenA = (3 * q.pA > N) & (3 * q.pA < 2 * N); I3 = q.s.fam("I3", q.w, 0.5); isp = q.w["isp"]
    emit(dict(ledger=ledger()))
    for u in (3.0, 3.5, 4.0, 4.5, 5.0, 6.0):
        for win, k, kA, Ir in (("all", np.ones(len(q.mc), bool), np.ones(q.npc, bool), q.I5), ("central", cen, cenA, q.I5), ("central+I3", cen, cenA, q.I5 + I3)):
            S = (q.mf ** u > N) & k; SA = (q.mfA ** u > N) & kA; M = int(SA.sum()); P = int((SA & isp).sum()); L = float(q.lamA[SA].sum()); Wo = {str(o): int((SA & (q.OmA == o)).sum()) for o in range(2, 7) if (SA & (q.OmA == o)).any()}
            d = dict(u=u, win=win, real=dict(M=M, P=P, L_over_M=r3(L / M), W=Wo, W3_over_M=r3(Wo.get("3", 0) / M), ledger_check=r3((M - L) / 2 - sum(v for o, v in Wo.items() if int(o) % 2 == 1) - P)), rho={})
            g = q.vec(1.0 * S)
            for tg, eps in [("G1", None)] + [("BV%g" % e, e) for e in EPS]:
                r = q.solve(Ir, eps, obj="lin", lin=g); d["rho"][tg] = None if r is None else r3((r["val"] + S.sum()) / M)     # min fake rough mass / real rough mass (primes included in real)
                if u == 4.0 and win == "all" and tg == "BV%g" % EPS[0] and r is not None: d["vacating_world"] = q.profile(r["x"]); d["vacating_cap"] = r3(r["x"].max())
                if u == 5.0 and win == "central+I3" and tg == "BV%g" % EPS[0] and r is not None: d["vacating_world"] = q.profile(r["x"]); d["vacating_cap"] = r3(r["x"].max())
            emit(d)
    for eps in EPS[:1]:
        emit(dict(base="I5+I3+T(th2)", eps=eps, Bstar={str(th): (lambda r: None if r is None else r3(r["val"]))(q.solve(q.I5 + I3, eps, fixed=q.T(th))) for th in (0.0, 0.1, 0.2, 0.3)}))
    # T-axis translation: max over worlds of (L_S - delta M_S)/M_real, delta = 1-2c ; <0 for all worlds <=> T(th2)+odd-layer bound closes the ledger
    for u, win, k, Ir, cs in ((4.0, "all", np.ones(len(q.mc), bool), q.I5, (0.49927925, 0.45, 0.3, 0.1)), (5.0, "central+I3", cen, q.I5 + I3, (0.40, 0.3, 0.2))):
        S = (q.mf ** u > N) & k; M = int(((q.mfA ** u > N) & (cenA if win != "all" else True)).sum())
        for eps in EPS[:1]:
            for c in cs:
                dl = 1 - 2 * c; v = {}
                for th in (0.0, 0.2, 0.3, 0.4, 0.45, 0.5):
                    g3 = q.vec(((q.Om == 3) - c) * S)      # odd-layer bound W3 <= c M as hard row; objective max L - delta M
                    r = q.solve(Ir, eps, fixed=q.T(th), hard=[(g3, -float((((q.Om == 3) - c) * S).sum()))], obj="lin", lin=-q.vec((q.lam - dl) * S))
                    v[str(th)] = None if r is None else r3((-r["val"] + float(((q.lam - dl) * S).sum())) / M)
                emit(dict(axis="max (L-(1-2c)M)/M_real | I+T(th2), W3<=cM", u=u, win=win, eps=eps, c=c, delta=r3(dl), val=v))
elif mode == "ledger":      # unsifted ledger cut: P=(M-L)/2-W3-W5-W7-...; pin M (I row d=1), L (T_1), odd layer counts; tolerance frontier
    isp = q.w["isp"]; P = int(isp.sum()); mk = lambda f, tol: (q.vec(f), 0.0, tol)       # rows on composites only: target sum x f = 0 (prime side contributes its own f, handled below)
    def row(fA, tol):          # fA over all complements; datum: sum_comp (1+x) f = sum_all f  <=> sum_comp x f = sum_prime f
        return (q.vec(fA[q.c]), float(fA[isp].sum()), tol)
    lamA = q.lamA; odd = [o for o in range(3, 10, 2) if (q.OmA == o).any()]
    emit(dict(ledger=ledger(), odd_layers=odd, P_over_M=r3(P / q.npc)))
    for eps in EPS:
        for kap in (0.1, 0.25, 0.5, 0.75, 1.0, 1.5):          # L to +-kap*P
            for e in (0.0, 0.05, 0.1, 0.2, 0.4):                # each odd layer count to +-e*P
                rows = [row(lamA, kap * P)] + [row(1.0 * (q.OmA == o), e * P + 1e-9) for o in odd]
                r = q.solve(q.I5, eps, fixed=rows); emit(dict(cut="T1@kap*P + odd counts@e*P", eps=eps, kap=kap, e=e, n_odd=len(odd), Bstar=None if r is None else r3(r["val"])))
        for drop in odd:                                         # drop one odd layer: where does the world go
            rows = [row(lamA, 0.25 * P)] + [row(1.0 * (q.OmA == o), 0.05 * P) for o in odd if o != drop]
            r = q.solve(q.I5, eps, fixed=rows); d = dict(cut="drop layer %d" % drop, eps=eps, Bstar=None if r is None else r3(r["val"]))
            if r is not None: pr = q.profile(r["x"]); d["shares"] = {k: pr[k]["share"] for k in pr if k in "23456789"}
            emit(d)
open(H + "/near.jsonl", "a").write("".join(json.dumps(r) + "\n" for r in out))
