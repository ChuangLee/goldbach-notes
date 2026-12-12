# x/rev/gen/R4/two_sa.py -- two-sided worlds, support search.  taustar(k,B|D) = min tolerance (sigma units) at which a world f in [0,B] on an
#   independent set of G_W (W = k consecutive even N ending at N0) matches D.   D="A": AP mod q<=sqrt(N0) + intervals >= 2 sqrt(N0), row tol tau*sqrt(count)
#   D="F": A at tau=2 fixed + |f^(alpha)-S(alpha)| <= tauF*sqrt(n) on alpha=j/(2 N0) (search on every 4th alpha, final value on the full grid)
#   D="G": A-rows with the GRH-shaped tolerance kap*sqrt(N0)log(N0)/(8 pi) per row, minimise kap
# Search: annealing on maximal independent sets (move: insert v, drop its neighbours, refill), objective = LP value.  Analytic floor for F: tauF >= dbar/sqrt(k(B+3)).
# RUN: tools/run-limited.sh -m 2 python3 x/rev/gen/R4/two_sa.py N0 D moves k1,k2,.. B1,B2,..     memory < 300 MB at N0=4096
import sys, os, json, math, numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
H = os.path.dirname(os.path.abspath(__file__)); N0 = int(sys.argv[1]); Dm = sys.argv[2]; moves = int(sys.argv[3]); KS = [int(v) for v in sys.argv[4].split(",")]; BS = [float(v) for v in sys.argv[5].split(",")]
sv = np.ones(N0 + 1, bool); sv[:2] = False
for i in range(2, int(N0 ** .5) + 1):
    if sv[i]: sv[i * i::i] = False
P = np.nonzero(sv)[0]; P = P[P > 2]; n = len(P); idx = -np.ones(N0 + 1, int); idx[P] = np.arange(n); Q = int(N0 ** .5); h0 = 2 * Q
I = []; J = []; cnt = []; i = 0
for q in range(1, Q + 1):
    r = P % q
    for a in np.unique(r):
        if math.gcd(int(a), q) > 1: continue
        ix = np.nonzero(r == a)[0]; I += [i] * len(ix); J += list(ix); cnt.append(len(ix)); i += 1
h = N0 // 2
while h >= h0:
    b = P // h
    for a in np.unique(b): ix = np.nonzero(b == a)[0]; I += [i] * len(ix); J += list(ix); cnt.append(len(ix)); i += 1
    h //= 2
M = sp.csc_matrix((np.ones(len(I)), (I, J)), shape=(i, n)); cnt = np.array(cnt, float); sig = np.sqrt(cnt); G1 = math.sqrt(N0) * math.log(N0) / (8 * math.pi)
C = None
if Dm == "F":
    al = np.arange(1, N0 + 1) / (2.0 * N0); ph = 2 * np.pi * np.outer(al, P); C = np.vstack([np.cos(ph), np.sin(ph)]); del ph; c0 = C.sum(1); sub = np.r_[np.arange(3, N0, 4), N0 + np.arange(3, N0, 4)]
def graph(k):
    a = []; b = []
    for j in range(k):
        N = N0 - 2 * j; q = N - P; ok = (q >= 3) & (q <= N0); ok[ok] &= sv[q[ok]]; a.append(np.nonzero(ok)[0]); b.append(idx[q[ok]])
    a = np.concatenate(a); b = np.concatenate(b); return sp.csr_matrix((np.ones(len(a)), (a, b)), shape=(n, n))
def ev(S, B, full=False):
    Ms = M[:, S].tocsr(); ns = Ms.shape[1]; one = np.ones((Ms.shape[0], 1))
    if Dm == "A": blocks = [sp.hstack([Ms, -sig[:, None]]), sp.hstack([-Ms, -sig[:, None]])]; rhs = [cnt, -cnt]
    elif Dm == "G": blocks = [sp.hstack([Ms, -G1 * one]), sp.hstack([-Ms, -G1 * one])]; rhs = [cnt, -cnt]
    else:
        rr = np.arange(2 * N0) if full else sub; Cs = C[rr][:, S]; e = math.sqrt(n) * np.ones((len(rr), 1))
        blocks = [sp.hstack([Ms, 0 * one]), sp.hstack([-Ms, 0 * one]), sp.csr_matrix(np.hstack([Cs, -e])), sp.csr_matrix(np.hstack([-Cs, -e]))]; rhs = [cnt + 2 * sig, -(cnt - 2 * sig), c0[rr], -c0[rr]]
    r = linprog(np.r_[np.zeros(ns), 1.0], A_ub=sp.vstack(blocks).tocsr(), b_ub=np.concatenate(rhs), bounds=[(0, B)] * ns + [(0, None)], method="highs")
    return float(r.fun) if r.status == 0 else float("inf")
out = []; rng = np.random.default_rng(11)
for k in KS:
    A = graph(k); adj = [np.array(r, int) for r in A.tolil().rows]; loop = A.diagonal() > 0; dbar = float(A.sum() / n)
    def fill(S, order):
        blocked = np.zeros(n, int)
        for v in np.nonzero(S)[0]: blocked[adj[v]] += 1
        for v in order:
            if not S[v] and not loop[v] and blocked[v] == 0: S[v] = True; blocked[adj[v]] += 1
        return S
    for B in BS:
        best = None; STR = [float(v) for v in sys.argv[6].split(",")] if len(sys.argv) > 6 else []      # optional stripe periods L: start from {p: ||p/L - beta|| < 1/4 - k/L}, beta=(N0/L-1/2)/2
        for start in range(max(3, len(STR))):
            if STR:
                if start >= len(STR): break
                L = STR[start]; ph = (P / L - (N0 / L - 0.5) / 2) % 1.0; dd = np.minimum(ph, 1 - ph); S0 = (dd < 0.25 - k / L) & ~loop
                bad = np.asarray(A[S0][:, S0].sum(1)).ravel() > 0; S0[np.nonzero(S0)[0][bad]] = False; S = S0
            else: S = fill(np.zeros(n, bool), rng.permutation(n))
            v0 = ev(S, B)
            if best is None or v0 < best[0]: best = (v0, S.copy()); bestL = STR[start] if STR else None
        cur, S = best; first = cur; T = 0.02
        for it in range(moves):
            v = int(rng.integers(n))
            if S[v] or loop[v]: continue
            S2 = S.copy(); S2[adj[v]] = False; S2[v] = True; nb = np.unique(np.concatenate([adj[u] for u in adj[v]] + [np.zeros(0, int)])) if len(adj[v]) else np.zeros(0, int)
            S2 = fill(S2, rng.permutation(nb) if len(nb) else []); v2 = ev(S2, B)
            if v2 <= cur or rng.random() < math.exp(-(v2 - cur) / T): cur, S = v2, S2
            if cur < best[0]: best = (cur, S.copy())
        d = dict(mode="stripe" if STR else "sa", L=bestL, N0=N0, n=n, D=Dm, k=k, B=B, dbar=round(dbar, 3), dens=round(float(best[1].mean()), 4), start=round(first, 4), taustar=round(best[0], 4), moves=moves)
        if Dm == "F": d["taustar_full"] = round(ev(best[1], B, True), 4); d["floor"] = round(dbar / math.sqrt(k * (B + 3)), 4)
        out.append(d); print(json.dumps(d), flush=True)
        np.save(os.path.join(H, "worlds2_%d_%s_k%d_B%g.npy" % (N0, Dm, k, B)), P[best[1]])
open(H + "/two.jsonl", "a").write("".join(json.dumps(r) + "\n" for r in out))
