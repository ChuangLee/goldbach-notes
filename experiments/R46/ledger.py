# R46 ledger.py -- the product-formula ledger for Goldbach.  For every prime p < N:  log(N-p) = sum_q v_q(N-p) log q  (exact).
# Sum over p and split by window: small primes q <= sqrt N (visible to distribution in progressions) and the one large factor q > sqrt N.
# The large window splits by the cofactor m = (N-p)/q: m = 1 is Goldbach, m >= 2 are the sibling problems p + m q = N.
# RUN: tools/run-limited.sh -m 2 python3 -u experiments/R46/ledger.py
import numpy as np, json, os, math
out = []
for N in [int(t) for t in os.environ.get("NS", "1000000,4000000,16000000").split(",")]:
    spf = np.zeros(N + 1, np.int32)
    for i in range(2, int(N ** .5) + 1):
        if spf[i] == 0:
            s = spf[i * i::i]; s[s == 0] = i
    spf[spf == 0] = np.arange(N + 1, dtype=np.int32)[spf == 0]; spf[:2] = 1
    isp = spf == np.arange(N + 1); isp[:2] = False
    p = np.flatnonzero(isp[:N]); p = p[p > 2] if N % 2 == 0 else p; a = (N - p).astype(np.int64); a = a[a > 1]
    total = float(np.log(a).sum()); rN = int(isp[a].sum()); sq = math.isqrt(N)
    small = 0.0; cur = a.copy(); om = np.zeros(len(a), np.int32)                # strip prime factors <= sqrt N
    while True:
        f = spf[cur]; act = (cur > 1) & (f <= sq) & (f > 1)
        if not act.any(): break
        small += float(np.log(f[act]).sum()); cur[act] //= f[act]; om[act] += 1
    big = cur > 1                                                               # remaining factor is a prime q > sqrt N ; cofactor has Omega = om
    largeq = float(np.log(cur[big]).sum()); m = (a // cur)
    by_om = {int(k): float(np.log(cur[big & (om == k)]).sum()) for k in range(0, 7)}
    cnt_om = {int(k): int((big & (om == k)).sum()) for k in range(0, 7)}
    odd = sum(v for k, v in by_om.items() if k % 2 == 0); even = sum(v for k, v in by_om.items() if k % 2 == 1)   # Omega(N-p) = om+1
    row = dict(N=N, primes=len(a), total_log=total, small_window=small, large_window=largeq, small_frac=small / total, large_frac=largeq / total,
               goldbach_r=rN, goldbach_mass=by_om[0], goldbach_share_of_total=by_om[0] / total, one_over_logN=1 / math.log(N),
               large_window_by_Omega_of_cofactor={k: round(v / largeq, 4) for k, v in by_om.items()}, counts=cnt_om,
               Omega_odd_share_in_large_window=odd / (odd + even), no_large_factor=int((~big).sum()))
    print(json.dumps(row), flush=True); out.append(row)
json.dump(out, open(os.path.dirname(os.path.abspath(__file__)) + ("/ledger.json" if "NS" not in os.environ else "/ledger-big.json"), "w"), indent=1)
