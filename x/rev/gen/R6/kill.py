# x/rev/gen/R6/kill.py -- adversarial worlds against the ledger subtree LED: kill matrix (leaf x world), minimal dead sets, cheapest counterexample programs.
#   base data: Type-I(1/2) in G1+BV(eps).  leaves: c6.W6.leaves (finite shadows of HLmu TSF T1P ODDc T1s W635 CN3s T5q OL4 WZ3 MLB).
#   world = prime-free selector passing base; a leaf-set F is alive iff a world holds every leaf of F.  maximal alive sets <-> minimal dead sets (cuts) by hitting-set duality.
# RUN: tools/run-limited.sh -m 2 python3 x/rev/gen/R6/kill.py N eps[,eps..] [named|enum|cheap|transport]      N=16384: 0.4 s per LP, < 0.5 GB; N=65536: named/transport only locally
import sys, os, json, math, itertools, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from c6 import W6, r3, H, cellw
N = int(sys.argv[1]); EPS = [float(v) for v in sys.argv[2].split(",")]; modes = sys.argv[3].split(",") if len(sys.argv) > 3 else ["named", "enum", "cheap"]
q = W6(N); out = []; WD = os.path.normpath(os.path.join(H, "..", "..", "pred", "worlds"))
LED = [["HLmu"], ["TSF"], ["T1P", "ODDc"], ["T1s", "W635"], ["CN3s", "T5q"], ["OL4", "MLB", "WZ3"]]
def emit(d): d = dict(N=N, **d); out.append(d); print(json.dumps(d), flush=True)
def base_use(x, eps):            # share of the BV budget used by a given world, and number of rows beyond G1
    e = np.array([abs(float(r @ x) - b) for r, b, _ in q.I5]); return r3(e.sum() / (eps * q.npc)), int((e > q.G1).sum())
def shares(x):
    pr = q.profile(x); return {k: pr[k]["share"] for k in pr if k in "23456789"}
def kind(sh, x):                 # name of the world family by where the prime mass went
    S = (q.mf ** 4 > N); rough = float((1 + x[q.col])[S].sum()) / max(1, int((q.mfA ** 4 > N).sum()))
    k = max(sh, key=lambda z: sh[z]); return {"2": "reservoir(Om=2)", "3": "odd3", "4": "even4", "5": "odd5"}.get(k, "Om" + k) + ("+vacated" if rough < 0.5 else "")
if "named" in modes:
    import importlib.util as _iu
    lib = q.s.S and __import__("lib")
    for eps in EPS[:1]:
        L = q.leaves(eps); cols = {}
        for W in ["liouville", "odd", "random", "rough", "hole", "rough100", "rough300"]:
            c = lib.ctx(N, W); k = c["m"] > 1; w = c["w"][k]; x = np.zeros(q.n); x[q.col] = w[q.c] - 1
            sc = q.npr / max(1e-9, float(x[q.col].sum()))   # rescaled twin: same shape, total mass matched to the real one (row d=1 exact)
            for tag, xx in ((W, x), (W + "*", np.maximum(-1, (1 + x) * (q.npc / max(1e-9, float((1 + x[q.col]).sum()))) - 1) * (x != 0) + 0 * x if W in ("rough", "hole", "rough100", "rough300") else None)):
                if xx is None: continue
                if tag.endswith("*"): xx = np.zeros(q.n); xx[q.col] = (w[q.c] * (q.npc / max(1e-9, float(w[q.c].sum())))) - 1
                u, nb = base_use(xx, eps); cols[tag] = dict(base_bv_use=u, base_rows_over_G1=nb, cap=r3(float(xx.max())), resid=q.resid(L, xx), holds=q.holds(L, xx), shares=shares(xx))
        emit(dict(mode="named", eps=eps, leaves=list(L), worlds=cols))
if "enum" in modes:
    for eps in EPS:
        L = q.leaves(eps); names = list(L); g = q.base(eps); alive = {}; dead = []; nlp = 0
        for k in range(0, len(names) + 1):
            for F in itertools.combinations(names, k):
                fs = frozenset(F)
                if any(d <= fs for d in dead): continue
                r = q.run(g, L, F); nlp += 1
                if r is None: dead.append(fs)
                else: alive[fs] = r
        mx = [F for F in alive if not any(F < G for G in alive)]
        cuts = sorted([sorted(d) for d in dead], key=lambda z: (len(z), z))
        emit(dict(mode="enum", eps=eps, leaves=names, lps=nlp, alive=len(alive), minimal_dead=cuts, n_max=len(mx)))
        C, cn = q.cells(10); W = []
        for i, F in enumerate(sorted(mx, key=lambda z: (-len(z), sorted(z)))):
            r = alive[F]; x = r["x"]; sh = shares(x); rs = q.resid(L, x); hd = q.holds(L, x)
            rc = q.run(g, L, sorted(F), C=C); prog = None
            wid = "led_%d_%g_%02d" % (N, eps, i)
            if rc is not None:
                prog = dict(N=N, eps=eps, G=10, kind="cell", holds=sorted(F), breaks=sorted(set(names) - F), cap=r3(rc["val"]), w={k: round(float(1 + v), 5) for k, v in zip(cn, rc["y"]) if abs(v) > 1e-9})
            else:
                xc = x[q.col]; prog = dict(N=N, eps=eps, kind="pt", holds=sorted(F), breaks=sorted(set(names) - F), cap=r3(r["val"]), pt=[[int(m), round(float(1 + v), 5)] for m, v in zip(q.mc, xc) if abs(v) > 1e-9])
            json.dump(prog, open(os.path.join(WD, wid + ".json"), "w"))
            W.append(dict(id=wid, holds=sorted(F), breaks=sorted(set(names) - F), cap=r3(r["val"]), cap_cell=None if rc is None else r3(rc["val"]), shares=sh, kind=kind(sh, x), resid=rs, also_holds=[n for n in names if hd[n] and n not in F], zero=r3(float((x[q.col] < -1 + 1e-7).mean()))))
        emit(dict(mode="worlds", eps=eps, worlds=W))
        K = [[int(n in w["holds"]) for w in W] for n in names]; emit(dict(mode="K", eps=eps, rows=names, cols=[w["id"] for w in W], K=K, led_cut_hit=[[int(not set(c) <= set(w["holds"])) for w in W] for c in LED]))
if "cheap" in modes:
    for eps in EPS:
        L = q.leaves(eps); g = q.base(eps); C, cn = q.cells(10)
        for cut in LED:
            res = []
            for drop in cut:
                F = [n for n in cut if n != drop]; r = q.run(g, L, F)
                if r is None: res.append(dict(drop=drop, Bstar=None)); continue
                x = r["x"]; rs = q.resid(L, x); rc = q.run(g, L, F, C=C)
                res.append(dict(drop=drop, Bstar=r3(r["val"]), Bstar_cell=None if rc is None else r3(rc["val"]), miss=rs[drop], shares=shares(x), kind=kind(shares(x), x), zero=r3(float((x[q.col] < -1 + 1e-7).mean())), n_cells=None if rc is None else int((np.abs(rc["y"]) > 1e-9).sum()), _rc=rc))
            ok = [z for z in res if z["Bstar"] is not None]; full = q.run(g, L, cut); best = min(ok, key=lambda z: z["Bstar"]) if ok else None
            if best is not None and best["_rc"] is not None:
                wid = "cheap_%d_%g_%s" % (N, eps, "-".join(cut)); rc = best["_rc"]
                json.dump(dict(N=N, eps=eps, G=10, kind="cell", cut=cut, drop=best["drop"], cap=best["Bstar_cell"], w={k: round(float(1 + v), 5) for k, v in zip(cn, rc["y"]) if abs(v) > 1e-9}), open(os.path.join(WD, wid + ".json"), "w")); best["id"] = wid
            for z in res: z.pop("_rc", None)
            emit(dict(mode="cheap", eps=eps, cut=cut, dead=full is None, Bstar_full=None if full is None else r3(full["val"]), drops=res, cheapest=None if best is None else [best["drop"], best["Bstar"], best.get("id")]))
if "transport" in modes:         # programs written at N0 evaluated at this N: does the same cell table still pass base and hold its leaves
    N0 = int(sys.argv[4]); mf = q.s.S["mf"]
    for eps in EPS:
        L = q.leaves(eps); rows = []
        for fn in sorted(os.listdir(WD)):
            if not (fn.startswith("led_%d_%g_" % (N0, eps)) or fn.startswith("cheap_%d_%g_" % (N0, eps))): continue
            T = json.load(open(os.path.join(WD, fn)))
            if T["kind"] != "cell": continue
            w = np.array([T["w"].get(cellw.key(v, mf, N, T["G"]), 1.0) for v in q.mc]); x = np.zeros(q.n); x[q.col] = w - 1
            u, nb = base_use(x, eps); hd = q.holds(L, x); want = T.get("holds") or [n for n in T["cut"] if n != T["drop"]]
            rows.append(dict(id=fn[:-5], base_bv_use=u, rows_over_G1=nb, mass=r3(float(w.sum()) / q.npc), kept=[n for n in want if hd[n]], lost=[n for n in want if not hd[n]]))
        emit(dict(mode="transport", N0=N0, eps=eps, rows=rows))
open(H + "/kill.jsonl", "a").write("".join(json.dumps(r) + "\n" for r in out))
