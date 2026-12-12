# x/rev/gen/R4/grh.py -- family table and cuts under the GRH-shaped tolerance.
#   tolerance models for the theorem rows (Type-I of {N-p}, any modulus, any window):
#     R  : tau*sqrt(sum f^2), tau=1                      (round 3; Montgomery/random scale, not a theorem)
#     G1 : sqrt(N) log(N)/(8 pi) per row, independent of d (GRH with the Schoenfeld-shaped constant; theorem shape)
#     G2 : sqrt(N) log(N)^2 per row                      (constant-free GRH statement; exceeds pi(N) for N < ~3e7: vacuous at every N in reach)
#   open-leaf rows (lambda-twisted T, Omega counts, tau mod 4) keep their own leaf-defined tolerance tau*sqrt(sum f^2).
#   I-type beyond 1/2 is also a GRH theorem row under G1 (I.7g below): shows what it buys.
# RUN: tools/run-limited.sh -m 3 python3 x/rev/gen/R4/grh.py N [quick]        memory as gen/R3/price.py (N=65536: < 0.5 GB)
import sys, os, json, math, numpy as np
from common import LP, leaves, H
N = int(sys.argv[1]); quick = len(sys.argv) > 2; s = LP([N]); w = s.W[0]; c = ~w["isp"]; G1 = math.sqrt(N) * math.log(N) / (8 * math.pi); out = []
def emit(d): d = dict(mode="grh", N=N, G1=round(G1, 2), sqrt_pi=round(math.sqrt(len(w["m"])), 2), **d); out.append(d); print(json.dumps(d), flush=True)
r3 = lambda v: None if v is None else round(v, 4)
g = lambda rows, k=1.0: [(r, b, k * G1) for r, b, _ in rows]
I_R = s.fam("I", w, 0.5); I = g(I_R); I7 = g(s.fam("I", w, 0.7)[len(I_R):]); I3 = g(s.fam("I3", w, 0.5))
nvac = sum(1 for r, b, t in I_R if t * t < G1)          # rows whose whole count A_d is below the tolerance
emit(dict(info=dict(rows_I=len(I), rows_with_A_d_below_G1=nvac, d_eff=int(2 * (len(I) - nvac)), th1_eff=r3(math.log(max(2 * (len(I) - nvac), 2)) / math.log(N)), G2_over_pi=r3(math.sqrt(N) * math.log(N) ** 2 / len(w["m"])))))
TH = [0.0, 0.1, 0.2, 0.3, 0.4, 0.45, 0.5]; T = {th: (s.fam("T", w, th) if th > 0 else []) for th in TH}
base = {}
for th in TH: base[th] = s.solve(I + T[th], mode="cap")[0]
emit(dict(fam="base", Bstar={str(t): r3(v) for t, v in base.items()}))
for kap in (0.5, 2.0):
    emit(dict(fam="base", kappa=kap, Bstar={str(t): r3(s.solve(g(I_R, kap) + T[t], mode="cap")[0]) for t in ([0.0, 0.3, 0.4, 0.45, 0.5] if not quick else [0.0, 0.4])}))
F = {"I.7g": I7, "I3g": I3, "CNT2": s.fam("CNT2", w), "CNT3": s.fam("CNT3", w), "CNT23": s.fam("CNT23", w), "CNT234": s.fam("CNT234", w), "TAU4": s.fam("TAU4", w), "T.0": s.fam("T", w, 1e-9)}
ths = [0.0, 0.2, 0.3, 0.4]
for nm, f in F.items():
    if quick and nm in ("I.7g", "TAU4", "CNT234"): continue
    B = {th: s.solve(I + T[th] + f, mode="cap")[0] for th in ths}
    emit(dict(fam=nm, rows=len(f), Bstar={str(t): r3(v) for t, v in B.items()}, shift_log2={str(t): (None if v is None else (r3(math.log2(v / base[t])) if base[t] and base[t] > 0 and v > 0 else "base<=0")) for t, v in B.items()},
              pi=1.0 if B[0.0] is None else (r3(1 - base[0.0] / B[0.0]) if B[0.0] > 0 else 0.0)))
cuts = {"I3,CNT3,T.0": I3 + F["CNT3"] + F["T.0"], "I.7,CNT2,CNT3": I7 + F["CNT23"], "CNT3,T.3": F["CNT3"] + T[0.3], "I.7,T.4": I7 + T[0.4], "I3,I.7,T.3": I3 + I7 + T[0.3], "I3,CNT3,T.2": I3 + F["CNT3"] + T[0.2],
        "CNT23,T.2": F["CNT23"] + T[0.2], "CNT23,T.3": F["CNT23"] + T[0.3], "CNT234,T.3": F["CNT234"] + T[0.3], "CNT23,T.4": F["CNT23"] + T[0.4], "CNT3,T.4": F["CNT3"] + T[0.4], "T.5": T[0.5], "CNT3,T.45": F["CNT3"] + T[0.45], "CNT23,T.45": F["CNT23"] + T[0.45]}
for nm, rows in cuts.items():
    v = s.solve(I + rows, mode="cap")[0]; emit(dict(cut=nm, Bstar=r3(v), dead=v is None))
L = leaves(s, w); hard = {}
for nm in ("OL", "RLd", "RC3", "WZS", "LAY"):
    gg, Mm = L[nm]; o = np.zeros(s.n); o[s.pos[w["m"][c]]] = gg[c]; hard[nm] = (o, -float(gg[c].sum()))
for pair in (("OL",), ("RLd",), ("RC3",), ("WZS",), ("LAY",), ("RC3", "RLd"), ("OL", "WZS"), ("OL", "RLd"), ("OL", "RC3")):
    for extra, rows in (("", []), ("+I3g", I3), ("+T.3", T[0.3])):
        if quick and extra: continue
        v = s.solve(I + rows, mode="cap", hard=[hard[x] for x in pair])[0]; emit(dict(hard="&".join(pair) + extra, Bstar=r3(v), dead=v is None, pi=1.0 if v is None else (r3(1 - base[0.0] / v) if v > 0 else 0.0)))
open(H + "/grh.jsonl", "a").write("".join(json.dumps(r) + "\n" for r in out))
