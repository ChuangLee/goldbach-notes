# L21: Lambda-weighted Goldbach sums G(N)=sum_{a+b=N} Lambda(a)Lambda(b), N<=X, and singular series S(N).
# RUN: tools/run-limited.sh -m 3 python3 experiments/L21-lambda/gen.py
# Memory: X=1.6e7. rfft of 2^25 float64 (268MB) -> complex 2^24+1 (268MB) -> irfft 268MB. Peak ~1.1G.
import numpy as np, math, scipy.fft as sf, sys
X = 16_000_000
out = "experiments/L21-lambda/data/"
s = np.ones(X + 1, dtype=bool); s[:2] = False
for i in range(2, int(X**0.5) + 1):
    if s[i]: s[i*i::i] = False
pr = np.nonzero(s)[0]; del s
n = 1 << 25
lam = np.zeros(n, dtype=np.float64)
lam[pr] = np.log(pr)
for p in pr[pr <= int(X**0.5)]:
    q = int(p) * int(p)
    while q <= X:
        lam[q] = math.log(p); q *= int(p)
F = sf.rfft(lam, workers=2); del lam
F *= F
G = sf.irfft(F, n=n, workers=2)[:X + 1].copy(); del F
# singular series for even N=2m
C2 = 0.6601618158468696
S = np.full(X // 2 + 1, 2 * C2, dtype=np.float64)
for p in pr[1:]:
    p = int(p)
    if p > X // 2: break
    S[p::p] *= (p - 1) / (p - 2)
m = np.arange(X // 2 + 1, dtype=np.float64); m[0] = 1
Ge = G[::2][:X // 2 + 1]
y = (Ge - S * 2 * m) / np.sqrt(S * 2 * m); y[0] = 0
np.save(out + "y.npy", y.astype(np.float32)); np.save(out + "S.npy", S.astype(np.float32))
print("done; sample N=10^6: G=%.3f  S*N=%.3f  y=%.3f" % (Ge[500000], S[500000] * 1e6, y[500000]))
