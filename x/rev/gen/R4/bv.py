# x/rev/gen/R4/bv.py -- the theorem tolerance for Type-I rows: GRH per modulus AND Bombieri-Vinogradov / Elliott-Halberstam in mean.
#   rows d<=N^th1 (class N mod d):  |E_d| <= G1 = sqrt(N)log(N)/(8 pi)  (GRH shape, each d)   and   sum_d |E_d| <= eps * pi(N)   (BV for th1<=1/2: theorem with eps=(log N)^-A; th1>1/2: EH(th1), open leaf)
#   open-leaf rows (T, CNT, hard inequalities) as in grh.py.  B* = min cap of a prime-free selector world.
# RUN: tools/run-limited.sh -m 3 python3 x/rev/gen/R4/bv.py N [quick]      memory: dense rows x cols as price.py + (#I rows) extra columns
import sys, os, json, math, numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
from common import LP, leaves, H
N = int(sys.argv[1]); quick = len(sys.argv) > 2; s = LP([N]); w = s.W[0]; c = ~w["isp"]; n = s.n; G1 = math.sqrt(N) * math.log(N) / (8 * math.pi); npc = len(w["m"]); out = []
def emit(d): d = dict(mode="bv", N=N, **d); out.append(d); print(json.dumps(d), flush=True)
r3 = lambda v: None if v is None else round(v, 4)
def solve(Irows, eps, other=(), hard=(), per=G1):
    A = np.array([r for r, _, _ in Irows]); b = np.array([v for _, v, _ in Irows]); E = len(A); Z = lambda r, k: sp.csr_matrix((r, k))
    blocks = [sp.hstack([sp.csr_matrix(A), -sp.identity(E), Z(E, 1)]), sp.hstack([sp.csr_matrix(-A), -sp.identity(E), Z(E, 1)]), sp.hstack([Z(1, n), sp.csr_matrix(np.ones((1, E))), Z(1, 1)])]; rhs = [b, -b, [eps * npc]]
    if other:
        A2 = np.array([r for r, _, _ in other]); b2 = np.array([v for _, v, _ in other]); t2 = np.array([v for _, _, v in other])
        blocks += [sp.hstack([sp.csr_matrix(A2), Z(len(A2), E + 1)]), sp.hstack([sp.csr_matrix(-A2), Z(len(A2), E + 1)])]; rhs += [b2 + t2, -(b2 - t2)]
    for g, h in hard: blocks.append(sp.hstack([sp.csr_matrix(g[None, :]), Z(1, E + 1)])); rhs.append([h])
    blocks.append(sp.hstack([sp.identity(n), Z(n, E), -sp.csr_matrix(np.ones((n, 1)))])); rhs.append(np.zeros(n))
    r = linprog(np.r_[np.zeros(n + E), 1.0], A_ub=sp.vstack(blocks).tocsr(), b_ub=np.concatenate([np.asarray(v, float) for v in rhs]), bounds=[(-1, None)] * n + [(0, per)] * E + [(0, None)], method="highs")
    return float(r.fun) if r.status == 0 else None
I5 = s.fam("I", w, 0.5); I6 = s.fam("I", w, 0.6); I7 = s.fam("I", w, 0.7); I3 = s.fam("I3", w, 0.5)
slackR = sum(t for _, _, t in I5) / npc; emit(dict(info=dict(G1=r3(G1), pi=npc, R_total_slack_over_pi=r3(slackR), inv_log=r3(1 / math.log(N)), inv_log2=r3(1 / math.log(N) ** 2))))
T = {th: s.fam("T", w, th) for th in (0.2, 0.3, 0.4, 0.5)}; T[0.0] = []; C2 = s.fam("CNT2", w); C3 = s.fam("CNT3", w); T0 = s.fam("T", w, 1e-9)
L = leaves(s, w); hard = {}
for nm in ("OL", "RLd", "RC3", "WZS"):
    gg, Mm = L[nm]; o = np.zeros(n); o[s.pos[w["m"][c]]] = gg[c]; hard[nm] = (o, -float(gg[c].sum()))
EPS = [0.01, 0.03, 0.1, 0.3] if not quick else [0.03, 0.1]
for eps in EPS:
    emit(dict(fam="base", lvl=0.5, eps=eps, Bstar={str(t): r3(solve(I5, eps, T[t])) for t in ((0.0, 0.2, 0.3, 0.4, 0.5) if not quick else (0.0, 0.3, 0.5))}))
    cuts = {"CNT2,CNT3": (I5, C2 + C3, []), "CNT3,T.0": (I5, C3 + T0, []), "CNT3,T.2": (I5, C3 + T[0.2], []), "CNT3,T.3": (I5, C3 + T[0.3], []), "CNT2,CNT3,T.2": (I5, C2 + C3 + T[0.2], []), "OL": (I5, [], ["OL"]), "OL,WZS": (I5, [], ["OL", "WZS"]), "RC3,RLd": (I5, [], ["RC3", "RLd"]),
            "RC3,RLd,I3": (I5 + I3, [], ["RC3", "RLd"]), "EH.6:CNT2,CNT3": (I6, C2 + C3, []), "EH.7:CNT2,CNT3": (I7, C2 + C3, []), "EH.7:T.3": (I7, T[0.3], []), "EH.7:T.4": (I7, T[0.4], []), "EH.7:OL": (I7, [], ["OL"]), "EH.6:CNT3,T.2": (I6, C3 + T[0.2], [])}
    for nm, (Ir, oth, hd) in cuts.items():
        if quick and nm in ("CNT3,T.0", "EH.6:CNT3,T.2", "RC3,RLd", "EH.7:T.3"): continue
        v = solve(Ir, eps, oth, [hard[x] for x in hd]); emit(dict(cut=nm, eps=eps, Bstar=r3(v), dead=v is None))
    # the same with relative 10% on the counts
    rel = lambda rows, e: [(r, b, e * t * t) for r, b, t in rows]
    for nm, Ir in (("CNT2,CNT3@10%", I5), ("EH.6:CNT2,CNT3@10%", I6), ("EH.7:CNT2,CNT3@10%", I7)):
        v = solve(Ir, eps, rel(C2, 0.1) + rel(C3, 0.1)); emit(dict(cut=nm, eps=eps, Bstar=r3(v), dead=v is None))
open(H + "/bv.jsonl", "a").write("".join(json.dumps(r) + "\n" for r in out))
