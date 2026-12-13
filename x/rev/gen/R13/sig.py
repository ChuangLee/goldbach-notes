# [A] R13: 把 R12 的新世界放进账本叶坐标系（R6 的 11 叶），与 kill.json 的列签名比对；附 X01 读数。
# RUN: tools/run-limited.sh -m 2 python3 x/rev/gen/R13/sig.py -> x/rev/gen/R13/sig.json
import os, sys, json, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "..", "R6"))
from c6 import W6
out = []
kill = json.load(open(os.path.join(H, "..", "..", "kill.json")))
for K, files in [(14, ["world_R_14", "world_14_0.5", "world_14_0.75"]), (12, ["world_R_12"])]:
    N = 1 << K; s = W6(N); L = s.leaves(0.1); names = kill["leaves"]
    known = {}
    t = kill["tables"].get("%d|0.1" % N)
    if t:
        for j, c in enumerate(t["cols"]): known["".join(str(r[j]) for r in t["K"])] = c
    for fn in files:
        T = json.load(open(os.path.join(H, "..", "R12", fn + ".json"))); d = dict(zip(T["m"], T["w"]))
        x = np.zeros(s.n); x[s.col] = [d[int(v)] for v in s.mc]
        pm = sum(d[int(v)] for v in s.m[s.w["isp"]])
        res = s.resid(L, x); hold = s.holds(L, x)
        sig = "".join("1" if hold[nm] else "0" for nm in names)
        row = dict(world=fn, N=N, val=T["val"], prime_mass_dropped=round(pm, 2), cap=round(float(x.max()), 3), sig=sig, leaves=names, resid={k: res[k] for k in names},
                   same_as=known.get(sig), holds=[nm for nm in names if hold[nm]], breaks=[nm for nm in names if not hold[nm]])
        out.append(row); print(json.dumps(row, ensure_ascii=False), flush=True)
json.dump(out, open(os.path.join(H, "sig.json"), "w"), indent=0)
