# x/rev/gen/R4/relax.py -- how strong must the open leaves of the cut {I3w, CN3, TW0} be?  relative tolerances instead of sqrt:
#   TW0: |T_1(N)| <= eps * #{p<N}   (Lu-Wang-Wu arXiv:2610.20242 gives o(pi(x)) for mu(p+2); Goldbach shift h~x under quasi-RH per their Remark 3)
#   CN3: |#{Omega(N-p)=3} - main| <= del * count ;   CN2 likewise (cut {I7, CN2, CN3})
#   I rows: R (tau sqrt(A_d)) or G1 (sqrt(N) log N / 8 pi).   Output: B*(eps,del) grid; None = no prime-free world.
# RUN: tools/run-limited.sh -m 3 python3 x/rev/gen/R4/relax.py N
import sys, os, json, math, numpy as np
from common import LP, H
N = int(sys.argv[1]); s = LP([N]); w = s.W[0]; G1 = math.sqrt(N) * math.log(N) / (8 * math.pi); out = []; npc = len(w["m"])
def emit(d): d = dict(mode="relax", N=N, **d); out.append(d); print(json.dumps(d), flush=True)
r3 = lambda v: None if v is None else round(v, 4)
def rel(rows, e, cnt): return [(r, b, e * cnt) for r, b, _ in rows]
I3 = s.fam("I3", w, 0.5); I = s.fam("I", w, 0.5); I7 = s.fam("I", w, 0.7); T0 = s.fam("T", w, 1e-9); C3 = s.fam("CNT3", w); C2 = s.fam("CNT2", w)
n3 = float((s.S["Om"][w["m"]] == 3).sum()); n2 = float((s.S["Om"][w["m"]] == 2).sum()); E = [float(v) for v in sys.argv[2].split(",")] if len(sys.argv) > 2 else [0.003, 0.01, 0.02, 0.05, 0.1, 0.2]; modes = sys.argv[3].split(",") if len(sys.argv) > 3 else ["R", "G1"]
emit(dict(info=dict(pi=npc, n2=n2, n3=n3, sqrt_rel=dict(T=r3(1 / math.sqrt(npc)), C3=r3(1 / math.sqrt(n3)), C2=r3(1 / math.sqrt(n2))))))
for tm, base in (("R", I3), ("G1", [(r, b, G1) for r, b, _ in I3])):
    if tm not in modes: continue
    for e in E:
        emit(dict(cut="I3,CNT3,T.0", Itol=tm, eps=e, Bstar_by_del={str(d): r3(s.solve(base + rel(T0, e, npc) + rel(C3, d, n3), mode="cap")[0]) for d in E}))
for e in E:
    emit(dict(cut="I.7,CNT2,CNT3", Itol="R", del2=e, Bstar_by_del3={str(d): r3(s.solve(I7 + rel(C2, e, n2) + rel(C3, d, n3), mode="cap")[0]) for d in E}))
open(H + "/relax.jsonl", "a").write("".join(json.dumps(r) + "\n" for r in out))
