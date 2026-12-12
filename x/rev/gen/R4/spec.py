# x/rev/gen/R4/spec.py -- Type-II with the universal quantifier = operator-norm constraint, by cutting planes.
#   block K: rows k in (K,2K] odd, cols l; R_W[k,l] = w(kl)[kl in C] - rho(kl),  C={N-p},  rho(m) = c0 * prod_{q|m, q odd, q !| N} (q-1)/(q-2)   (sum rho = #C over odd m<N, (m,N)=1)
#   real world: s_K = ||R||_op.   leaf SPEC(c): ||R_W||_op <= c*s_K for every block K = N^(1/2)/2, N^(1/2)/4, N^(1/2)/8.   w = 1+x on composite complements, 0 on prime ones.
#   B*(I(1/2)+T(th2)+SPEC(c)) by: LP -> top-3 singular triplets (u,v) of each violated block -> cut  u^T R_W v <= c s_K  (linear in x) -> repeat.
#   reference: s_rand = median ||.||_op of the same matrix with C replaced by a Bernoulli(rho) set (20 draws); random-coefficient II of round 3 has pi=0.
# RUN: tools/run-limited.sh -m 3 python3 x/rev/gen/R4/spec.py N [maxit]       memory: blocks <= 64 x 512 dense, cuts dense rows over n cols: < 0.5 GB at N=65536
import sys, os, json, math, numpy as np
from common import LP, H
N = int(sys.argv[1]); maxit = int(sys.argv[2]) if len(sys.argv) > 2 else 40; s = LP([N]); w = s.W[0]; m = w["m"]; isp = w["isp"]; n = s.n; out = []
def emit(d): d = dict(mode="spec", N=N, **d); out.append(d); print(json.dumps(d), flush=True)
r3 = lambda v: None if v is None else round(float(v), 4)
mfi = s.S["mf"]; g = np.ones(N + 1)
for q in range(3, N + 1, 2):
    if mfi[q] == q and N % q: g[q::q] *= (q - 1) / (q - 2)
odd = np.arange(1, N, 2); odd = odd[np.gcd(odd, N) == 1]; inC = np.zeros(N + 1, bool); inC[m] = True; c0 = inC[odd].sum() / g[odd].sum(); rho = np.zeros(N + 1); rho[odd] = c0 * g[odd]
sq = int(round(N ** .5)); blocks = []
for K in (sq // 2, sq // 4, sq // 8):
    ks = np.arange(K + 1, 2 * K + 1); ks = ks[ks % 2 == 1]; Lmax = N // (K + 1); R = np.zeros((len(ks), Lmax + 1)); ent = []          # ent: (row, col, var index or -1)
    for i, k in enumerate(ks):
        l = np.arange(1, N // k + 1); mm = k * l; ok = (mm % 2 == 1) & (np.gcd(mm, N) == 1); R[i, l[ok]] = inC[mm[ok]] - rho[mm[ok]]
        for ll in l[ok & inC[mm]]:
            j = s.pos[k * ll]
            if j >= 0: ent.append((i, ll, j))
    ent = np.array(ent); sK = np.linalg.norm(R, 2); rng = np.random.default_rng(5); sr = []
    for _ in range(20):
        Rr = np.zeros_like(R)
        for i, k in enumerate(ks):
            l = np.arange(1, N // k + 1); mm = k * l; ok = (mm % 2 == 1) & (np.gcd(mm, N) == 1); Rr[i, l[ok]] = (rng.random(ok.sum()) < rho[mm[ok]]) - rho[mm[ok]]
        sr.append(np.linalg.norm(Rr, 2))
    blocks.append(dict(K=K, R=R, ent=ent, s=sK)); emit(dict(block=K, shape=list(R.shape), entries=len(ent), s_real=r3(sK), s_rand_med=r3(np.median(sr)), s_rand_max=r3(max(sr)), ratio=r3(sK / np.median(sr))))
def RW(b, x):
    M = b["R"].copy(); e = b["ent"]; np.add.at(M, (e[:, 0], e[:, 1]), x[e[:, 2]]); return M
I = s.fam("I", w, 0.5)
for th in (0.0, 0.3):
    D = I + (s.fam("T", w, th) if th > 0 else []); B0, r0 = s.solve(D, mode="cap"); x0 = r0.x[:n]
    emit(dict(th2=th, B0=r3(B0), base_world_norm_over_real=[r3(np.linalg.norm(RW(b, x0), 2) / b["s"]) for b in blocks]))
    for c in (3.0, 2.0, 1.5, 1.2, 1.0):
        cuts = []; v, r = B0, r0; it = 0; status = "ok"
        while it < maxit:
            x = r.x[:n]; new = 0
            for b in blocks:
                U, S, Vt = np.linalg.svd(RW(b, x), full_matrices=False)
                for q in range(3):
                    if S[q] > c * b["s"] * 1.002:
                        u = U[:, q]; vv = Vt[q]; e = b["ent"]; gvec = np.zeros(n); np.add.at(gvec, e[:, 2], u[e[:, 0]] * vv[e[:, 1]]); cuts.append((gvec, c * b["s"] - float(u @ b["R"] @ vv))); new += 1
            if not new: break
            v, r = s.solve(D, mode="cap", hard=cuts); it += 1
            if v is None: status = "dead"; break
        else: status = "maxit"
        emit(dict(th2=th, c=c, Bstar=r3(v), status=status, iters=it, cuts=len(cuts), pi=1.0 if v is None else r3(1 - B0 / v) if v > 0 else 0.0, shift_log2=None if v is None else r3(math.log2(v / B0)),
                  norms=None if v is None else [r3(np.linalg.norm(RW(b, r.x[:n]), 2) / b["s"]) for b in blocks]))
open(H + "/spec.jsonl", "a").write("".join(json.dumps(r) + "\n" for r in out))
