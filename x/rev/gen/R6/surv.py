# x/rev/gen/R6/surv.py -- survival table: four theorem-tolerance cuts + six ledger cuts, by N and eps (tolerance class G1+BV(eps); eps="log" = 1/log N, "G1" = no mean budget).
#   entry = None (dead: no prime-free world holds the cut) or B* (min cap of a world holding all leaves of the cut)
# RUN: tools/run-limited.sh -m 3 python3 x/rev/gen/R6/surv.py N [eps,..]     N=2^14: 30 s; 2^16: ~5 min, <1.5 GB; 2^18: dense rows ~0.5 GB x 3 copies; 2^20 -> [B]
import sys, os, json, math, numpy as np, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from c6 import W6, r3, H
N = int(sys.argv[1]); EPS = sys.argv[2].split(",") if len(sys.argv) > 2 else ["0.3", "0.1", "log", "0.03"]; q = W6(N); t0 = time.time()
lv = __import__("c5").leaves(q.s, q.w); hardR = {nm: (q.vec(g[q.c]), -float(g[q.c].sum())) for nm, (g, M) in lv.items()}; C3 = q.s.fam("CNT3", q.w)
out = dict(N=N, npc=q.npc, P=q.npr, G1=r3(q.G1), tab={})
for e in EPS:
    eps = None if e == "G1" else (1 / math.log(N) if e == "log" else float(e)); L = q.leaves(0.1 if eps is None else eps); g = q.base(eps); g3 = q.base(eps, 0.5, True); row = {}
    def B(r): return None if r is None else r3(r["val"])
    row["base"] = B(q.solve(g)); row["base+I3"] = B(q.solve(g3))
    row["T.5"] = B(q.solve(g, fixed=q.T(0.5)))
    row["CNT3,T.3"] = B(q.solve(g, fixed=C3 + q.T(0.3)))
    row["OL,WZSw(ratio)"] = B(q.solve(g, hard=[hardR["OL"], hardR["WZS"]]))
    row["RC3,RLd|I3"] = B(q.solve(g3, hard=[hardR["RC3"], hardR["RLd"]]))
    for cut in (["HLmu"], ["TSF"], ["T1P", "ODDc"], ["T1s", "W635"], ["CN3s", "T5q"], ["OL4", "WZ3"], ["OL4", "MLB", "WZ3"]):
        row[",".join(cut)] = B(q.run(g, L, cut))
    out["tab"][e] = row; print(json.dumps(dict(N=N, eps=e, row=row, sec=round(time.time() - t0))), flush=True)
open(H + "/surv.jsonl", "a").write(json.dumps(out) + "\n")
