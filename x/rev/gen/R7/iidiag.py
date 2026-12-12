# x/rev/gen/R7/iidiag.py -- what the operator norm of R_W sees in a T(th2) world: Frobenius / row / column norms against the top singular value, localisation of the top pairs,
#   and the flat-world test: B*(I+T(th2)) with the weights restricted to {0, 1+t} patterns is not an LP; instead second-moment profile E[w^2]/E[w] by Omega layer and by divisor class.
# RUN: tools/run-limited.sh -m 2 python3 x/rev/gen/R7/iidiag.py N
import sys, os, json, math, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.normpath(os.path.join(H, "..", "R6")))
from c6 import W6, r3
N = int(sys.argv[1]); q = W6(N); s = q.s; n = q.n; S = s.S; mff = S["mf"]; out = []
OUT = os.path.join(H, "iidiag.jsonl"); assert os.path.dirname(os.path.realpath(OUT)) == os.path.realpath(H)
g = np.ones(N + 1)
for p in range(3, N + 1, 2):
    if mff[p] == p and N % p: g[p::p] *= (p - 1) / (p - 2)
odd = np.arange(1, N, 2); odd = odd[np.gcd(odd, N) == 1]; inC = np.zeros(N + 1, bool); inC[q.m] = True; c0 = inC[odd].sum() / g[odd].sum(); rho = np.zeros(N + 1); rho[odd] = c0 * g[odd]
sq = int(round(N ** .5)); blocks = []
for K in (sq // 2, sq // 4, sq // 8):
    ks = np.arange(K + 1, 2 * K + 1); ks = ks[ks % 2 == 1]; Lmax = N // (K + 1); R = np.zeros((len(ks), Lmax + 1)); ent = []
    for i, k in enumerate(ks):
        l = np.arange(1, N // k + 1); mm = k * l; ok = (mm % 2 == 1) & (np.gcd(mm, N) == 1); R[i, l[ok]] = inC[mm[ok]] - rho[mm[ok]]
        for ll in l[ok & inC[mm]]:
            j = s.pos[k * ll]
            if j >= 0: ent.append((i, ll, j))
    blocks.append(dict(K=K, ks=ks, R=R, ent=np.array(ent), s=float(np.linalg.norm(R, 2))))
def RW(b, x):
    M = b["R"].copy(); e = b["ent"]; np.add.at(M, (e[:, 0], e[:, 1]), x[e[:, 2]]); return M
pr_ = lambda v: float((v ** 2).sum() ** 2 / (v ** 4).sum())
for th in (0.0, 0.2, 0.3):
    D = q.I5 + (q.T(th) if th > 0 else []); B0, r0 = s.solve(D, mode="cap"); x = r0.x[:n]; xc = x[q.col]; w = 1 + xc; rec = dict(N=N, th2=th, B0=r3(B0), blocks=[])
    for b in blocks:
        M = RW(b, x); U, Sg, Vt = np.linalg.svd(M, full_matrices=False); R = b["R"]; rn = np.linalg.norm(M, axis=1); rr = np.linalg.norm(R, axis=1); cn = np.linalg.norm(M, axis=0); cr = np.linalg.norm(R, axis=0)
        isP = 1.0 * (mff[b["ks"]] == b["ks"]); u = U[:, 0]
        rec["blocks"].append(dict(K=b["K"], spec=r3(Sg[0] / b["s"]), sv_over_s=[r3(v / b["s"]) for v in Sg[:6]], frob=r3(np.linalg.norm(M) / np.linalg.norm(R)), frob_over_s=r3(np.linalg.norm(M) / b["s"]), real_frob_over_s=r3(np.linalg.norm(R) / b["s"]),
                                  maxrow_over_s=r3(rn.max() / b["s"]), real_maxrow_over_s=r3(rr.max() / b["s"]), maxcol_over_s=r3(cn.max() / b["s"]), real_maxcol_over_s=r3(cr.max() / b["s"]),
                                  top_u_participation=r3(pr_(u) / len(u)), top_v_participation=r3(pr_(Vt[0]) / Vt.shape[1]), top_u_mass_on_prime_k=r3(float((u ** 2 * isP).sum())), prime_k_share=r3(float(isP.mean())),
                                  corr_u2_rownorm2=r3(float(np.corrcoef(u ** 2, rn ** 2)[0, 1]))))
    lay = {}
    for o in range(2, 7):
        k = q.Om == o
        if k.any(): lay[str(o)] = dict(cnt=int(k.sum()), mass=r3(float(w[k].sum())), m2_over_m1=r3(float((w[k] ** 2).sum() / max(1e-9, w[k].sum()))))
    rec["w2_over_w1"] = r3(float((w ** 2).sum() / w.sum())); rec["by_layer"] = lay; rec["zero"] = r3(float((w < 1e-7).mean())); rec["max_w"] = r3(float(w.max()))
    out.append(rec); print(json.dumps(rec), flush=True)
open(OUT, "a").write("".join(json.dumps(r) + "\n" for r in out))
