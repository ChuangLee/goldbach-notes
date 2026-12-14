#!/usr/bin/env python3
# large-row reflected Gram.  rows a in [A,2A], A = N^c:  v_a(w) = Lambda(N - a w), w <= N/(2A).
# same-parity block (prime,prime) and cross-parity block (prime, semiprime) against Hardy-Littlewood.
# This is the counting form of the Lu-Wang-Wu type II sum  b(N-mn) = a(N-rs)  with dilations a,b of size N^c.
# parity world: weight (1 + lambda(a w)) on every row.
# usage: bridge.py N c [rows]
import sys, json, math, random
import numpy as np
N = int(eval(sys.argv[1])); c = float(sys.argv[2]); R = int(sys.argv[3]) if len(sys.argv) > 3 else 60
A = int(N ** c); W = N // (2 * A)
isp = np.ones(N + 1, dtype=bool); isp[:2] = False
for p in range(2, math.isqrt(N) + 1):
    if isp[p]: isp[p * p::p] = False
small = [p for p in range(2, 1500) if isp[p]]
lam = np.ones(W + 1, dtype=np.int8)
for p in range(2, W + 1):
    if isp[p]:
        q = p
        while q <= W: lam[q::q] *= -1; q *= p
random.seed(1)
pr = [a for a in range(A, 2 * A) if isp[a] and N % a]
sp = []
for a in range(A, 2 * A):
    if math.gcd(a, N) > 1 or isp[a]: continue
    for q in small:
        if q * q > a: break
        if a % q == 0:
            if isp[a // q] and a // q != q: sp.append(a)
            break
pr = random.sample(pr, min(R, len(pr))); sp = random.sample(sp, min(R, len(sp)))
w = np.arange(1, W + 1, dtype=np.int64)
logN = math.log(N)
def rows(L):
    V = np.zeros((len(L), W), dtype=np.float32)
    for i, a in enumerate(L):
        k = N - a * w; V[i] = np.where(isp[k], np.log(np.maximum(k, 2)), 0.0)
    return V
def S(a, b):
    s = 1.0
    for l in small:
        bad = set()
        for mm in (a, b):
            if mm % l: bad.add((N * pow(mm, -1, l)) % l)
            elif N % l == 0: return 0.0
        s *= (1 - len(bad) / l) / (1 - 1 / l) ** 2
    return s
def blk(V1, L1, V2, L2, same):
    G = V1.astype(np.float64) @ V2.astype(np.float64).T
    P = np.array([[S(a, b) for b in L2] for a in L1]) * W
    m = ~np.eye(len(L1), dtype=bool) if same else np.ones(G.shape, dtype=bool)
    return dict(pairs=int(m.sum()), mass_over_pred=round(float(G[m].sum() / P[m].sum()), 4),
                noise=round(float(1 / math.sqrt(max(G[m].sum() / logN ** 2, 1))), 4))
Vp, Vs = rows(pr), rows(sp)
out = dict(N=N, c=c, A=A, W=W, rows=[len(pr), len(sp)],
           real=dict(pp=blk(Vp, pr, Vp, pr, True), ps=blk(Vp, pr, Vs, sp, False), ss=blk(Vs, sp, Vs, sp, True)))
f = lam[1:W + 1].astype(np.float32)
Vpf, Vsf = Vp * (1 - f), Vs * (1 + f)
out["parity"] = dict(pp=blk(Vpf, pr, Vpf, pr, True), ps=blk(Vpf, pr, Vsf, sp, False), ss=blk(Vsf, sp, Vsf, sp, True))
print(json.dumps(out), flush=True)
