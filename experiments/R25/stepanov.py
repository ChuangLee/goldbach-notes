# R25: auxiliary integer A_N = prod_{p<N, p coprime N}(N-p). log-mass split at sqrt(N).
# usage: python3 stepanov.py out.json   (memory: int32 spf array of size N, < 0.2 GB)
import sys, json, math
import numpy as np
def spf_sieve(n):
    s = np.zeros(n+1, dtype=np.int32)
    for i in range(2, int(n**.5)+1):
        if s[i] == 0:
            v = s[i*i::i]; v[v == 0] = i
    idx = np.nonzero(s == 0)[0]; s[idx] = idx; s[0] = s[1] = 1
    return s
out = []
for N in [2**20, 2**22, 2042040, 4084080, 4194302]:
    s = spf_sieve(N); isp = (s == np.arange(N+1)); isp[:2] = False
    ps = np.nonzero(isp)[0]; ps = ps[(ps > 2) & (N % ps != 0) & (ps < N-1)]
    rows = N - ps; D = math.isqrt(N); L = math.log(N)
    small = np.zeros(len(rows)); big = np.zeros(len(rows)); om = np.zeros(len(rows), dtype=np.int32)
    m = rows.copy()
    while True:
        act = m > 1
        if not act.any(): break
        q = s[m[act]]; lq = np.log(q)
        sm = q <= D
        a = np.nonzero(act)[0]
        small[a[sm]] += lq[sm]; big[a[~sm]] += lq[~sm]; om[a] += 1
        m[act] //= q
    pi = len(rows); tot = np.log(rows).sum()
    # Type I prediction of the small part: sum over prime powers q^k <= ..., q<=D, q not | N, of log q / phi(q^k)
    pred = 0.0
    for q in np.nonzero(isp[:D+1])[0]:
        if N % q == 0: continue
        k = 1
        while q**k < N: pred += math.log(q)/((q-1)*q**(k-1)); k += 1
    u = big/L
    prime_rows = (om == 1)
    hist = np.histogram(u[u > 0], bins=[.5,.6,.7,.8,.9,.98,1.01])[0]/pi
    out.append(dict(N=N, pi=pi, small_over_piL=small.sum()/(pi*L), pred_over_L=pred/L,
        small_minus_pred_per_row=(small.sum()/pi - pred), big_over_piL=big.sum()/(pi*L),
        rows_with_big=float((u > 0).mean()), mean_u_given_big=float(u[u > 0].mean()),
        c1=int(prime_rows.sum()), c1_over_pi=float(prime_rows.mean()),
        prime_share_of_big=float(big[prime_rows].sum()/big.sum()), u_hist=[round(float(x), 5) for x in hist],
        second_moment_big=float((u**2).sum()/pi), second_moment_without_primes=float((u[~prime_rows]**2).sum()/pi)))
    print(out[-1], flush=True)
json.dump(out, open(sys.argv[1], 'w'), indent=1)
