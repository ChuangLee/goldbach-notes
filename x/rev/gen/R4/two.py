# x/rev/gen/R4/two.py -- two-sided fake worlds.  f>=0 on odd primes p<=N0, root_f(N)=sum_{a+b=N} f(a)f(b)=0 for every N in W_k={N0-2j, j<k}
#   <=> supp f independent in G_W (p~p' iff p+p' in W).  Data on f (linear): AP (classes mod q<=Q), INT (intervals of length >=h0), F (f^(alpha) on a grid).
#   B2*(k|D) = min cap t (f<=t) of such a world matching D; upper bounds from explicit supports (greedy / min-degree / stripes) + LP,
#   lower bound (dual-feasible point of the theta-SDP): t >= dbar / (-lambda_min(A - dbar/n J)).
# RUN: tools/run-limited.sh -m 2 python3 x/rev/gen/R4/two.py N0 [F]        memory: F rows dense 2*N0 x n float64 (N0=4096: 37 MB; N0=8192: 135 MB) x4 copies
import sys, os, json, math, numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
from scipy.sparse.linalg import eigsh
H = os.path.dirname(os.path.abspath(__file__)); N0 = int(sys.argv[1]); doF = len(sys.argv) > 2
sv = np.ones(N0 + 1, bool); sv[:2] = False
for i in range(2, int(N0 ** .5) + 1):
    if sv[i]: sv[i * i::i] = False
P = np.nonzero(sv)[0]; P = P[P > 2]; n = len(P); idx = -np.ones(N0 + 1, int); idx[P] = np.arange(n)
def graph(k):
    I = []; J = []
    for j in range(k):
        N = N0 - 2 * j; q = N - P; ok = (q >= 3) & (q <= N0); ok[ok] &= sv[q[ok]]
        I.append(np.nonzero(ok)[0]); J.append(idx[q[ok]])
    I = np.concatenate(I); J = np.concatenate(J); return sp.csr_matrix((np.ones(len(I)), (I, J)), shape=(n, n))
def indep(A, mode, rng, arg=None):
    adj = A.tolil().rows; alive = np.ones(n, bool); S = np.zeros(n, bool); loop = A.diagonal() > 0; alive[loop] = False
    if mode == "rand": order = rng.permutation(n)
    elif mode == "mindeg": order = np.argsort(np.asarray(A.sum(1)).ravel() + rng.random(n) * .5)
    elif mode == "stripe":                      # keep ||p/L - beta|| < 1/4 - del, beta = (N0/L - 1/2)/2 ; then greedy repair in stripe order
        L, dl = arg; ph = (P / L - (N0 / L - 0.5) / 2) % 1.0; d = np.minimum(ph, 1 - ph); alive &= d < 0.25 - dl; order = np.argsort(d)
    elif mode == "half": alive &= P < (N0 - 2 * arg) / 2; order = np.arange(n)
    for v in order:
        if alive[v]:
            S[v] = True; alive[adj[v]] = False
    return S
def data(tau, Q, h0, tolmode):
    rows = []; G1 = math.sqrt(N0) * math.log(N0) / (8 * math.pi)
    tol = (lambda c: tau * math.sqrt(c)) if tolmode == "R" else (lambda c: G1)
    for q in range(1, Q + 1):
        r = P % q; cnt = np.bincount(r, minlength=q)
        for a in np.nonzero(cnt)[0]: rows.append((np.nonzero(r == a)[0], cnt[a], tol(cnt[a])))
    h = N0 // 2
    while h >= h0:
        b = P // h; cnt = np.bincount(b)
        for a in np.nonzero(cnt)[0]: rows.append((np.nonzero(b == a)[0], cnt[a], tol(cnt[a])))
        h //= 2
    return rows
def lp(S, rows, F=None):
    col = -np.ones(n, int); col[S] = np.arange(S.sum()); ns = int(S.sum()); I = []; J = []; b = []; t = []
    for i, (ix, c, tl) in enumerate(rows):
        ix = ix[S[ix]]; I += [i] * len(ix); J += list(col[ix]); b.append(c); t.append(tl)
    M = sp.csr_matrix((np.ones(len(I)), (I, J)), shape=(len(rows), ns)); b = np.array(b, float); t = np.array(t)
    blocks = [M, -M]; rhs = [b + t, -(b - t)]
    if F is not None:
        C, eta = F; Cs = sp.csr_matrix(C[:, S]); c0 = C.sum(1); blocks += [Cs, -Cs]; rhs += [c0 + eta, -(c0 - eta)]
    M = sp.vstack(blocks); z = sp.csr_matrix((M.shape[0], 1)); M = sp.hstack([M, z])
    M = sp.vstack([M, sp.hstack([sp.identity(ns), -sp.csr_matrix(np.ones((ns, 1)))])]).tocsr(); rhs = np.concatenate(rhs + [np.zeros(ns)])
    r = linprog(np.r_[np.zeros(ns), 1.0], A_ub=M, b_ub=rhs, bounds=[(0, None)] * (ns + 1), method="highs")
    return (round(float(r.fun), 4), r.x[:ns]) if r.status == 0 else (None, None)
out = []
def emit(d): d = dict(N0=N0, n=n, **d); out.append(d); print(json.dumps(d), flush=True)
rng = np.random.default_rng(4); Q = int(N0 ** .5); h0 = 2 * Q
D = {"R1": data(1, Q, h0, "R"), "R2": data(2, Q, h0, "R"), "G": data(1, Q, h0, "G")}
C = None
if doF:
    al = np.arange(1, N0 + 1) / (2.0 * N0); ph = 2 * np.pi * np.outer(al, P); C = np.vstack([np.cos(ph), np.sin(ph)]); del ph
    Sr = np.abs(C[:N0].sum(1) + 1j * C[N0:].sum(1)); emit(dict(real_S=dict(sup_minor_over_sqrtn=round(float(Sr[(al > 0.02) & (al < 0.48)].max() / math.sqrt(n)), 3), rms_over_sqrtn=round(float(np.sqrt((Sr ** 2).mean() / n)), 3))))
for k in [1, 2, 4, 8, 16, 32, 64, 128, 256]:
    A = graph(k); dbar = float(A.sum() / n); E = A - dbar / n * sp.csr_matrix(np.ones((n, n))) if n < 3000 else None
    lmin = float(np.linalg.eigvalsh(E.toarray())[0]) if E is not None else None; lminA = float(eigsh(A, k=1, which="SA")[0][0])
    row = dict(k=k, dbar=round(dbar, 3), lam_min_E=None if lmin is None else round(lmin, 3), lam_min_A=round(lminA, 3), B_lower=None if lmin is None else round(dbar / -lmin, 4), B_hoffman=round(1 + dbar / -lminA, 4))
    sets = {"rand": indep(A, "rand", rng), "mindeg": indep(A, "mindeg", rng), "half": indep(A, "half", rng, k)}
    for L, dl in ((Q / 4, .02), (Q, .02), (4 * Q, .02), (16 * Q, .02)): sets["stripe%g" % (L / Q)] = indep(A, "stripe", rng, (L, dl))
    for nm, S in sets.items():
        res = dict(dens=round(float(S.mean()), 4))
        for dn, rows in D.items(): res[dn] = lp(S, rows)[0]
        if doF and nm in ("rand", "mindeg", "stripe0.25", "stripe1"):
            for c in (6, 4, 3, 2):
                res["F%d" % c] = lp(S, D["R2"], (C, c * math.sqrt(n)))[0]
        if doF:                                    # the world's own sup |f^-S| at flat weight 1/dens, in sqrt(n) units
            g = C[:, S].sum(1) / S.mean() - C.sum(1); res["flat_sup"] = round(float(np.abs(g[:N0] + 1j * g[N0:]).max() / math.sqrt(n)), 3)
        row[nm] = res
    emit(row)
open(H + "/two.jsonl", "a").write("".join(json.dumps(r) + "\n" for r in out))
