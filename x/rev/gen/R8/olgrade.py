# x/rev/gen/R8/olgrade.py -- graded parity leaf OL4(delta): L_w <= delta*M_w on S_4, with WZ3 (c3=(K/2)J(4) in units of P), base I(1/2) in G1+BV(eps).
#   prediction (ledger identity + budget law rho_S = rho0 - sl*eps): {OL4(delta), WZ3} has no prime-free world  <=>  (1-delta)*rho_S > thr_K/2 = 2 c3 P/M
# RUN: tools/run-limited.sh -m 2 python3 x/rev/gen/R8/olgrade.py N eps[,eps..]  -> appends x/rev/gen/R8/olgrade.jsonl
import sys, os, json, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.normpath(os.path.join(H, "..", "R6")))
from c6 import W6, r3
N = int(sys.argv[1]); q = W6(N); OUT = os.path.join(H, "olgrade.jsonl")
T6 = json.load(open(os.path.join(H, "..", "R6", "table.json")))["mlb"]["rows"]; c3 = [r["thr"]["K/2"] * r["M"] / (2 * r["P"]) for r in T6 if r["N"] == 16384 and r["win"] == "all" and r["u"] == 4.0][0]
S = (q.mf ** 4.0 > N); P = q.npr; Mre = float(S.sum()) + float((q.mfA ** 4.0 > N)[q.w["isp"]].sum())
for eps in [float(e) for e in sys.argv[2].split(",")]:
    g = q.base(eps); L = q.leaves(eps, u=4.0, c3=c3)
    r0 = q.solve(g, hard=[], obj="lin", lin=q.vec(1.0 * S)); rho = (float(S.sum()) + r0["val"]) / Mre           # min rough mass of a prime-free world
    rec = dict(N=N, eps=eps, c3=r3(c3), thr=r3(2 * c3 * P / Mre), rho_S=r3(rho), delta_pred=r3(1 - 2 * c3 * P / Mre / rho), rows=[])
    for d in (1.0, 0.6, 0.4, 0.3, 0.2, 0.15, 0.1, 0.08, 0.06, 0.04, 0.02, 0.0):
        f = (q.lam - d) * S; ol = [(q.vec(f), -float(f.sum()))]
        a = q.solve(g, hard=ol); b = q.solve(g, hard=ol + L["WZ3"][1])
        row = dict(delta=d, B_OL=None if a is None else r3(a["val"]), B_OL_WZ3=None if b is None else r3(b["val"]))
        if a is not None:
            w = 1 + a["x"]; C2 = (q.Om == 2) & S; row["c2"] = r3(float(w[C2].sum()) / max(float(C2.sum()), 1)); row["E2"] = r3((float((w ** 2).sum())) / (len(w) + P))
        rec["rows"].append(row)
    dead = [r["delta"] for r in rec["rows"] if r["B_OL_WZ3"] is None]; rec["delta_star_grid"] = max(dead) if dead else None
    print(json.dumps(rec), flush=True); open(OUT, "a").write(json.dumps(rec) + "\n")
