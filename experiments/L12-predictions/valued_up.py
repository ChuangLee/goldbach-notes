#!/usr/bin/env python3
"""P1: valued Tao uncertainty principle on Z/p.
Model: O/pi^K = F_p[t]/t^K for K<=p-1 (pi=1-zeta <-> t, zeta <-> u=1-t).
For |R|=|S|=k, the F_p-linear map  Phi_K: A^S -> A^R, f -> (sum_s f(s) u^{r s})_r , A=F_p[t]/t^K.
Claims tested:
 (a) K=k : ker Phi_k is contained in (tA)^S (no primitive kernel vector), dim_Fp ker = C(k,2).
 (b) K=k-1: ker Phi_{k-1} contains a primitive vector (sharpness).
 (c) for random primitive f with |supp f|=k valued in F_p[t]/t^(p-1):
     n0 = min_xi v(fhat(xi)) <= k-1 and  #{xi: v(fhat(xi)) > n0} <= n0.
"""
import itertools, random, sys
from math import comb

def upow(n, K, p):
    # (1-t)^n mod t^K mod p, 0<=n<p
    return [((-1)**m * comb(n, m)) % p for m in range(K)]

def rank_and_kernel(Mx, p):
    # Mx: list of rows mod p. returns kernel basis (column vectors) via RREF
    rows = [r[:] for r in Mx]; ncol = len(rows[0]); piv = []; r = 0
    for c in range(ncol):
        pr = None
        for i in range(r, len(rows)):
            if rows[i][c] % p: pr = i; break
        if pr is None: continue
        rows[r], rows[pr] = rows[pr], rows[r]
        inv = pow(rows[r][c], p-2, p)
        rows[r] = [(x*inv) % p for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c]:
                f = rows[i][c]
                rows[i] = [(a - f*b) % p for a, b in zip(rows[i], rows[r])]
        piv.append(c); r += 1
        if r == len(rows): break
    free = [c for c in range(ncol) if c not in piv]
    ker = []
    for fc in free:
        v = [0]*ncol; v[fc] = 1
        for i, pc in enumerate(piv):
            v[pc] = (-rows[i][fc]) % p
        ker.append(v)
    return ker

def phi_matrix(R, S, K, p):
    # unknowns: f(s)_m, s in S, m<K  -> index si*K+m ; outputs: (r, n) coefficient of t^n
    k = len(S); rows = []
    for r in R:
        pw = [upow((r*s) % p, K, p) for s in S]
        for n in range(K):
            row = [0]*(len(S)*K)
            for si in range(len(S)):
                for m in range(n+1):
                    row[si*K+m] = pw[si][n-m]
            rows.append(row)
    return rows

def check_pair(R, S, p):
    k = len(S)
    ker = rank_and_kernel(phi_matrix(R, S, k, p), p)
    okdim = (len(ker) == comb(k, 2))
    prim = any(v[si*k] % p for v in ker for si in range(k))
    sharp = True
    if k >= 2:
        ker2 = rank_and_kernel(phi_matrix(R, S, k-1, p), p)
        sharp = any(v[si*(k-1)] % p for v in ker2 for si in range(k))
    return okdim, (not prim), sharp

def run_exhaustive(p, sample=None, seed=1):
    random.seed(seed); tot = bad = 0
    for k in range(1, p):
        subs = list(itertools.combinations(range(p), k))
        pairs = ((R, S) for R in subs for S in subs)
        if sample is not None:
            pairs = ((random.choice(subs), random.choice(subs)) for _ in range(sample))
        for R, S in pairs:
            a, b, c = check_pair(R, S, p); tot += 1
            if not (a and b and c):
                bad += 1
                if bad < 5: print("  FAIL", p, R, S, a, b, c)
    print(f"p={p}: pairs tested {tot}, failures {bad} ({'sampled' if sample else 'exhaustive'})")

def polymul(a, b, K, p):
    c = [0]*K
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if i+j < K: c[i+j] = (c[i+j] + x*y) % p
    return c

def run_counts(p, trials, seed=2):
    random.seed(seed); K = p-1; worst = 0; viol = 0; hist = {}
    pw = {n: upow(n, K, p) for n in range(p)}
    for _ in range(trials):
        k = random.randint(1, p-1); S = random.sample(range(p), k)
        # adversarial-ish: start from a random f, primitive
        f = {s: [random.randrange(p) for _ in range(K)] for s in S}
        if all(f[s][0] == 0 for s in S): f[S[0]][0] = 1
        vals = []
        for xi in range(p):
            acc = [0]*K
            for s in S:
                pr = polymul(f[s], pw[(s*xi) % p], K, p)
                acc = [(x+y) % p for x, y in zip(acc, pr)]
            v = next((i for i, x in enumerate(acc) if x), K)  # K means >=K
            vals.append(v)
        n0 = min(vals); N = sum(1 for v in vals if v > n0)
        if n0 > k-1 or N > n0: viol += 1
        hist[(k, n0)] = max(hist.get((k, n0), 0), N)
    print(f"p={p}: random primitive f, trials {trials}, violations of [n0<=k-1 and #{{v>n0}}<=n0]: {viol}")

if __name__ == "__main__":
    run_exhaustive(5); run_exhaustive(7)
    run_exhaustive(11, sample=150); run_exhaustive(13, sample=60)
    for p in (5, 7, 11, 13): run_counts(p, 3000)
