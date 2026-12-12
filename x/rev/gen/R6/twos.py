# x/rev/gen/R6/twos.py -- non-pointwise exact identities: integer null space of the table of binary additive convolutions
#   C(f,g)(N)=sum_{a+b=N, a,b>=1} f(a)g(b), f,g in {1, 1_P, lam, mu, mu^2, tau, sigma, r2, chi4} against N-functions {1, N, N^2, N^3, sigma, N sigma, sigma_3, tau, r2, sigma*(4 not| d), S_f(N-1)}.
#   exact rational elimination (Fraction) on a row sample, verification on all rows.  Output: null-space basis, flagged by whether a 1_P column other than C(1,1_P) enters.
# RUN: tools/run-limited.sh -m 1 python3 x/rev/gen/R6/twos.py [X=1500]     (< 100 MB, ~1 min)
import sys, os, json, numpy as np
from fractions import Fraction
H = os.path.dirname(os.path.abspath(__file__)); X = int(sys.argv[1]) if len(sys.argv) > 1 else 1500
mf = np.zeros(X + 1, np.int64); Om = np.zeros(X + 1, np.int64); om = np.zeros(X + 1, np.int64); tau = np.zeros(X + 1, np.int64); sig = np.zeros(X + 1, np.int64); sig3 = np.zeros(X + 1, object); sst = np.zeros(X + 1, np.int64)
for i in range(2, X + 1):
    if mf[i] == 0:
        v = mf[i::i]; v[v == 0] = i; om[i::i] += 1; q = i
        while q <= X: Om[q::q] += 1; q *= i
n = np.arange(X + 1); chi4 = np.array([0, 1, 0, -1])[n % 4]; r2 = np.zeros(X + 1, np.int64)
for d in range(1, X + 1):
    tau[d::d] += 1; sig[d::d] += d; sig3[d::d] += d ** 3; r2[d::d] += 4 * chi4[d]
    if d % 4: sst[d::d] += d
lam = 1 - 2 * (Om & 1); lam[0] = 0; mu = np.where(Om == om, lam, 0); isp = ((mf == n) & (n > 1)).astype(np.int64)
F = {"1": np.ones(X + 1, np.int64), "P": isp, "lam": lam, "mu": mu, "musq": mu * mu, "tau": tau, "sig": sig, "r2": r2, "chi4": chi4}
for f in F.values(): f[0] = 0
names = []; cols = []; ks = list(F)
for i, a in enumerate(ks):
    for b in ks[i:]:
        c = np.convolve(F[a].astype(object), F[b].astype(object))[:X + 1]; names.append("C(%s,%s)" % (a, b)); cols.append(c)
Nn = n.astype(object)
for nm, v in (("one", Nn * 0 + 1), ("N", Nn), ("N^2", Nn ** 2), ("N^3", Nn ** 3), ("sig(N)", sig.astype(object)), ("N*sig(N)", Nn * sig), ("sig3(N)", sig3), ("tau(N)", tau.astype(object)), ("r2(N)", r2.astype(object)), ("sig*(N)", sst.astype(object))):
    names.append(nm); cols.append(v)
for a in ks[1:]:
    cs = np.cumsum(F[a].astype(object)); names.append("S_%s(N-1)" % a); cols.append(np.r_[0, cs[:-1]])
M = np.array(cols, dtype=object).T[4:]; K = M.shape[1]
rows = [[Fraction(int(v)) for v in M[i]] for i in range(0, min(len(M), 3 * K))]
piv = []; r = 0                                   # reduced row echelon
for c in range(K):
    p = next((i for i in range(r, len(rows)) if rows[i][c] != 0), None)
    if p is None: continue
    rows[r], rows[p] = rows[p], rows[r]; pv = rows[r][c]; rows[r] = [v / pv for v in rows[r]]
    for i in range(len(rows)):
        if i != r and rows[i][c] != 0:
            f = rows[i][c]; rows[i] = [a - f * b for a, b in zip(rows[i], rows[r])]
    piv.append(c); r += 1
free = [c for c in range(K) if c not in piv]; basis = []
for fc in free:
    v = [Fraction(0)] * K; v[fc] = Fraction(1)
    for i, pc in enumerate(piv): v[pc] = -rows[i][fc]
    ok = all(sum(int(M[i][j]) * v[j] for j in range(K) if v[j] != 0) == 0 for i in range(len(M)))
    rel = {names[j]: str(v[j]) for j in range(K) if v[j] != 0}; pcols = [k for k in rel if "P" in k.replace("S_P", "SP") and k != "C(1,P)"]
    basis.append(dict(rel=rel, verified_all_rows=ok, prime_columns=pcols))
out = dict(X=X, columns=K, rank=len(piv), nullity=len(free), relations=basis, with_prime=[b for b in basis if b["prime_columns"] and b["verified_all_rows"]])
json.dump(out, open(H + "/twos.json", "w"), indent=0); print(json.dumps(dict(columns=K, rank=len(piv), nullity=len(free), n_with_prime=len(out["with_prime"])))); [print(json.dumps(b)) for b in basis]
