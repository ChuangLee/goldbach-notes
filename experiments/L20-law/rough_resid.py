# L20: (mu or lambda)*1_{30-rough} worlds after removing a fitted main term a(N) + b(N)*S(N),
# S(N) = prod_{p | N, p > 29} (p-1)/(p-2), a, b piecewise constant on 40 blocks of the index range.  POST-HOC analysis.
# RUN: tools/run-limited.sh -m 2 python3 experiments/L20-law/rough_resid.py     (X=1.6e7 float32/float64 arrays, < 600 MB)
import numpy as np, math
X = 16_000_000; D = "experiments/L20-law/data/"
S = np.ones(X + 1)
s = np.ones(4001, bool); s[:2] = False
for i in range(2, 64):
    if s[i]: s[i * i::i] = False
for p in np.nonzero(s)[0]:
    if p > 29: S[::p] *= (p - 1) / (p - 2)
# primes > 4000 dividing N change S by < 0.03% each; ignored
def resid(z, idx, B=40):
    v = z[idx].astype(float); sv = S[idx]; out = np.empty_like(v); e = np.linspace(0, len(v), B + 1).astype(int)
    for i in range(B):
        a = slice(e[i], e[i + 1]); A = np.vstack([np.ones(e[i+1] - e[i]), sv[a]]).T
        out[a] = v[a] - A @ np.linalg.lstsq(A, v[a], rcond=None)[0]
    return out
def corr(x, y): return (x * y).sum() / math.sqrt((x * x).sum() * (y * y).sum())
for name, pk in (("zMR30", lambda k: (1 - 2 / k) / (1 - 2 / k**2) / math.sqrt(k)), ("zLR30", lambda k: 1 / math.sqrt(k))):
    z = np.load(D + name + ".npy", mmap_mode="r")
    for lo, hi in ((200_000, 400_000), (400_000, 800_000)):
        Ns = np.arange(lo, hi + 1, 2); y = resid(z, Ns); row = []
        for k in (2, 3, 5, 7, 4, 6, 31, 37):
            if k * hi > X: continue
            row.append("k=%d:%+.3f|%.3f" % (k, corr(resid(z, k * Ns), y), 0 if k < 30 else pk(k)))
        print(name, [lo, hi], "resid std %.3f  " % y.std(), " ".join(row))
