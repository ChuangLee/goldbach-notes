# R43 share.py -- how much of the Goldbach residual variance sits on class functions mod q <= Q (one-body part at level Q)?
# Spectrum of z(N) (even N in [X/2, X]); excess power within +-W bins of every rational j/q, q <= Q, over the white baseline.
# Controls: Cramer world (independent, density 1/log n) and a random residue sieve world, same pipeline.
# RUN: LOGX=22 tools/run-limited.sh -m 3 python3 -u experiments/R43/share.py
import numpy as np, json, os, math
LOGX = int(os.environ.get("LOGX", 22)); X = 1 << LOGX; z0 = int(X ** .5) + 1; rng = np.random.default_rng(7)
sv = np.ones(X + 1, bool); sv[:2] = False
for i in range(2, z0 + 1):
    if sv[i]: sv[i * i::i] = False
primes = np.flatnonzero(sv[: z0 + 1])
def world(kind):
    if kind == "primes": return sv, True
    if kind == "cramer":
        a = np.zeros(X + 1, bool); a[3:] = rng.random(X - 2) < 1 / np.log(np.arange(3, X + 1)); return a, False
    a = np.ones(X + 1, bool); a[:2] = False                      # random residue sieve: remove one random class mod each prime <= sqrt X
    for p in primes: a[int(rng.integers(p))::p] = False
    return a, None
def run(kind):
    ind, hl = world(kind); n = 2 * X + 2
    f = np.fft.rfft(ind.astype(np.float64), n); r = np.rint(np.fft.irfft(f * f, n)); del f
    N = np.arange(X // 2, X + 1, 2); r = r[N].copy(); L = len(N)
    if kind == "primes":
        w = np.zeros(X + 1); w[2:] = 1 / np.log(np.arange(2, X + 1)); f = np.fft.rfft(w, n); J = np.fft.irfft(f * f, n)[N].copy(); del f, w
        S = np.ones(L)
        for p in primes[1:]: S[N % p == 0] *= (p - 1) / (p - 2)
        base = S * J
    elif kind == "cramer":
        w = np.zeros(X + 1); w[3:] = 1 / np.log(np.arange(3, X + 1)); f = np.fft.rfft(w, n); base = np.fft.irfft(f * f, n)[N].copy(); del f, w
    else:
        base = None
    z = np.empty(L)
    for b in np.array_split(np.arange(L), 64):
        if base is None: zz = r[b] - r[b].mean()                 # sieve world: no closed main term, leave class structure in, only detrend
        else: c = (r[b] * base[b]).sum() / (base[b] ** 2).sum(); zz = (r[b] - c * base[b]) / np.sqrt(c * base[b])
        z[b] = (zz - zz.mean()) / zz.std()
    win = np.hanning(L); win /= math.sqrt((win ** 2).mean()); P = np.abs(np.fft.rfft(z * win)) ** 2 / L; M = len(P); W = 6
    used = np.zeros(M, bool); out = {}; exc = 0.0; tot = float(P[1:].sum()); q = 3; Qs = (3, 5, 7, 11, 15, 23, 31, 47, 63, 95, 127, 191, 255)
    for Q in Qs:
        while q <= Q:
            if q % 2:
                for j in range(1, q):
                    if math.gcd(j, q) > 1: continue
                    fr = j / q; fr = fr if fr <= 0.5 else 1 - fr; k = int(round(fr * L)); lo = max(1, k - W); hi = min(M, k + W + 1)
                    sel = ~used[lo:hi]; exc += float((P[lo:hi][sel] - 1).sum()); used[lo:hi] = True
            q += 1
        out[Q] = dict(share=exc / tot, bins_frac=float(used.mean()))
    print(kind, json.dumps(out), flush=True); return out
res = {k: run(k) for k in ("primes", "cramer", "sieve")}
json.dump(res, open(os.path.dirname(os.path.abspath(__file__)) + f"/share-{LOGX}.json", "w"), indent=1)
