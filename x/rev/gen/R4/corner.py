# x/rev/gen/R4/corner.py -- the corner of the phase line th1+th2>=1: I-type level th1 -> 1 (EH for the class a=N) against a tiny lambda-twist th2.
#   also with relative tolerance on the T rows (eps * A_d) instead of sqrt(A_d).     RUN: tools/run-limited.sh -m 3 python3 x/rev/gen/R4/corner.py N
import sys, os, json, math, numpy as np
from common import LP, H
N = int(sys.argv[1]); s = LP([N]); w = s.W[0]; out = []
def emit(d): d = dict(mode="corner", N=N, **d); out.append(d); print(json.dumps(d), flush=True)
r3 = lambda v: None if v is None else round(v, 4)
for t1 in (0.8, 0.9, 0.95, 1.0):
    I = s.fam("I", w, t1)
    for t2 in (1e-9, 0.05, 0.1, 0.15, 0.2):
        T = s.fam("T", w, t2); d = dict(th1=t1, th2=round(t2, 3), rows=[len(I), len(T)], Bstar=r3(s.solve(I + T, mode="cap")[0]))
        if t2 <= 0.1: d["Bstar_rel"] = {str(e): r3(s.solve(I + [(r, b, max(t, e * t * t)) for r, b, t in T], mode="cap")[0]) for e in (0.05, 0.1, 0.2)}     # tol = max(sqrt, eps*sum f^2)
        emit(d)
open(H + "/corner.jsonl", "a").write("".join(json.dumps(r) + "\n" for r in out))
