# x/rev/gen/R7/axis.py -- the L-pin axis refined: T(th2) at sqrt per row, th2 in 0..0.45, under I(1/2) in G1+BV(eps).
#   per th2: B* (min cap), where the prime mass sits (Omega share, smallest-factor band), which ledger leaves the min-cap world holds; same with the odd pins added (CN3s | ODDc | W635):
#   first dead th2 per odd pin = staircase height in continuous depth.
# RUN: tools/run-limited.sh -m 2 python3 x/rev/gen/R7/axis.py N eps [plain]     N=16384: 0.5 s per LP; N=65536: ~1 min per LP (plain only locally)
import sys, os, json, math, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.normpath(os.path.join(H, "..", "R6")))
from c6 import W6, r3
N = int(sys.argv[1]); eps = sys.argv[2]; eps = 1 / math.log(N) if eps == "log" else float(eps); plain = len(sys.argv) > 3
q = W6(N); L = q.leaves(eps); g = q.base(eps); out = []; OUT = os.path.join(H, "axis.jsonl"); assert os.path.dirname(os.path.realpath(OUT)) == os.path.realpath(H)
TH = [0.0, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45]
lg = np.log(q.mf) / math.log(N)
def desc(x, th):
    pr = q.profile(x); sh = {k: pr[k]["share"] for k in pr if k in "234567"}; xc = x[q.col]; top = max(sh, key=lambda z: sh[z])
    k = q.Om == int(top); above = r3(float(xc[k & (lg > th)].sum()) / q.npr); hd = q.holds(L, x)
    return dict(shares=sh, layer=int(top), layer_share=sh[top], layer_share_pmin_above_th2=above, zero=pr["zero"], holds="".join("1" if hd[n] else "0" for n in L))
for th in TH:
    fx = list(q.T(th)); rec = dict(N=N, eps=r3(eps), th2=th, rows=len(fx), leaves=list(L))
    r = q.solve(g, fixed=fx); rec["Bstar"] = None if r is None else r3(r["val"])
    if r is not None: rec.update(desc(r["x"], th))
    if not plain:
        for pin in ("CN3s", "W635", "ODDc"):
            r2 = q.solve(g, fixed=fx + L[pin][1]); rec["+" + pin] = None if r2 is None else dict(Bstar=r3(r2["val"]), **desc(r2["x"], th))
        for pb in ("OL4", "WZ3"):
            r2 = q.solve(g, fixed=fx, hard=L[pb][1]); rec["+" + pb] = None if r2 is None else r3(r2["val"])
    out.append(rec); print(json.dumps(rec), flush=True)
open(OUT, "a").write("".join(json.dumps(r) + "\n" for r in out))
