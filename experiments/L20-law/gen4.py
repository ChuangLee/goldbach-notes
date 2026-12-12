# L20 follow-up: g = mu * 1_{30-rough}  (no zeta(2s) pole at s=1/2, unlike lambda*1_{rough}).
# RUN ONLY AS:  tools/run-limited.sh -m 3 python3 experiments/L20-law/gen4.py experiments/L20-law/data
# Memory: X = 1.6e7, one FFT convolution of length 2^25 (peak about 1.0 GB), cap 3 GB.
import numpy as np, scipy.fft as sf, sys, math
out = sys.argv[1]; X = 16_000_000; n = 1 << 25; q = 30030
s = np.ones(X + 1, bool); s[:2] = False
for i in range(2, int(X ** .5) + 1):
    if s[i]: s[i * i::i] = False
primes = np.nonzero(s)[0]; del s
mu = np.ones(X + 1, np.int8); mu[0] = 0
for p in primes:
    p = int(p); mu[p::p] *= -1
    if p * p <= X: mu[::p * p] = 0
for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29): mu[::p] = 0
F = sf.rfft(mu.astype(np.float64), n, workers=2); F *= F
C = np.rint(sf.irfft(F, n, workers=2)[:X + 1]); del F
Nf = np.arange(X + 1, dtype=np.float64); Nf[0] = 1
z = (C / np.sqrt(Nf)).astype(np.float32); z[:1000] = 0; np.save(out + "/zMR30.npy", z); del C, Nf
def dm(idx, v):
    c = idx % q; s = np.bincount(c, weights=v, minlength=q); m = np.bincount(c, minlength=q)
    return v - s[c] / np.maximum(m[c], 1)
def jk(x, y, B=20):
    e = np.linspace(0, len(x), B + 1).astype(int)
    a = np.array([[(u[e[i]:e[i+1]] * v[e[i]:e[i+1]]).sum() for i in range(B)] for u, v in ((x, y), (x, x), (y, y))])
    t = a.sum(1); j = (t[0] - a[0]) / np.sqrt((t[1] - a[1]) * (t[2] - a[2]))
    return t[0] / math.sqrt(t[1] * t[2]), math.sqrt((B - 1) / B * ((j - j.mean()) ** 2).sum())
for lo, hi in ((200_000, 400_000), (400_000, 800_000)):
    Ns = np.arange(lo, hi + 1, 2); print("window", lo, hi, "std z %.4f" % z[Ns].std())
    for k in (2, 3, 5, 7, 4, 6, 31, 37):
        if k * hi > X: continue
        c, e = jk(dm(k * Ns, z[k * Ns].astype(float)), dm(Ns, z[Ns].astype(float)))
        pred = 0.0 if k < 30 else (1 - 2 / k) / (1 - 2 / k**2) / math.sqrt(k)
        print("  k=%2d  %+.4f(%.0f) | pred %+.4f (k!|N value)" % (k, c, 1000 * e, pred))
