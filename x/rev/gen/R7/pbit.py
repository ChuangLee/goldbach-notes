# x/rev/gen/R7/pbit.py -- rough parity bit by u: on S_u={P^-(N-p)>N^(1/u)} the leaves OL_u (L_S<=0), WZ3_u (W3_S<=c3(u) P, c3=(K/2)J(u) in units of P), MLB_u (M_S>=2.02 c3(u) P, 1% strict margin);
#   which subsets have a prime-free world under I(1/2) in G1+BV(eps).   c3(u) from gen/R6/table.json mlb thresholds: thr_K/2 = 2 c3 P/M.
# RUN: tools/run-limited.sh -m 2 python3 x/rev/gen/R7/pbit.py N eps
import sys, os, json, math, itertools, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.normpath(os.path.join(H, "..", "R6")))
from c6 import W6, r3
N = int(sys.argv[1]); eps = float(sys.argv[2]); q = W6(N); g = q.base(eps); out = []; OUT = os.path.join(H, "pbit.jsonl"); assert os.path.dirname(os.path.realpath(OUT)) == os.path.realpath(H)
T6 = json.load(open(os.path.join(H, "..", "R6", "table.json")))["mlb"]["rows"]; c3 = {r["u"]: r["thr"]["K/2"] * r["M"] / (2 * r["P"]) for r in T6 if r["N"] == 16384 and r["win"] == "all"}
for u in (3.5, 4.0, 4.5, 5.0):
    L = q.leaves(eps, u=u, m_lb=2.02 * c3[u], c3=c3[u]); S = (q.mfA ** u > N); odd = sorted({int(o) for o in q.OmA[S] if o % 2 and o > 1}); rec = dict(N=N, eps=eps, u=u, c3=r3(c3[u]), M=int(S.sum()), odd_layers_on_S=odd, sets={})
    for k in range(0, 4):
        for F in itertools.combinations(("OL4", "WZ3", "MLB"), k):
            r = q.run(g, L, F); rec["sets"]["+".join(F) or "-"] = None if r is None else r3(r["val"])
    out.append(rec); print(json.dumps(rec), flush=True)
open(OUT, "a").write("".join(json.dumps(r) + "\n" for r in out))
