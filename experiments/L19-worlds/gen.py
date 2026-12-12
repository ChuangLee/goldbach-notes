# L19: Liouville world and a ladder of w-rough worlds, same statistic as L18.
# RUN ONLY AS:  tools/run-limited.sh -m 3 python3 experiments/L19-worlds/gen.py experiments/L19-worlds/data
# Memory: X = 1.6e7, FFT length 2^25 (float64 array 256 MB; rfft 256 MB; irfft 256 MB) + a few (X+1) float64 arrays
# (128 MB each).  Peak about 1.3 GB, cap 3 GB.  Do not raise X.
# Outputs float32, length X+1:
#   zLq.npy  Liouville, quadratic part: C(N)/sqrt(N), C(N) = sum_{a=1}^{N-1} lambda(a) lambda(N-a)
#   zLr.npy  Liouville fake primes A={lambda=-1}: (r_A(N) - (N-1)/4)/sqrt((N-1)/4),  r_A = (N-1)/4 - L(N-1)/2 + C(N)/4
#   zR{w}.npy  w-rough numbers (same as L18) for w = 30, 1000, 3000
import numpy as np, scipy.fft as sf, sys
out = sys.argv[1]; X = 16_000_000; n = 1 << 25
def conv(v):
    F = sf.rfft(v, n, workers=2); F *= F
    return sf.irfft(F, n, workers=2)[:X + 1].copy()
def stat(name, z):
    z[:1000] = 0; np.save(out + "/" + name + ".npy", z.astype(np.float32))
    print(name, "mean %.4f std %.4f (even N in [2e5,X])" % (z[200000::2].mean(), z[200000::2].std()), flush=True)
s = np.ones(X + 1, bool); s[:2] = False
for i in range(2, int(X ** .5) + 1):
    if s[i]: s[i * i::i] = False
primes = np.nonzero(s)[0]; del s
lam = np.ones(X + 1, np.int8); lam[0] = 0
for p in primes:
    q = int(p)
    while q <= X:
        lam[q::q] *= -1; q *= int(p)
print("L(X) =", int(lam.sum(dtype=np.int64)), flush=True)
C = np.rint(conv(lam.astype(np.float64)))
Nf = np.arange(X + 1, dtype=np.float64); Nf[0] = 1
stat("zLq", C / np.sqrt(Nf))
Lsum = np.cumsum(lam, dtype=np.int64).astype(np.float64)      # L(N)
Lm1 = np.concatenate(([0.0], Lsum[:-1]))                     # L(N-1)
m = np.maximum((Nf - 1) / 4, 1)
stat("zLr", (-Lm1 / 2 + C / 4) / np.sqrt(m))
del C, Lsum, Lm1, m, lam, Nf
def rough(w):
    a = np.ones(X + 1, bool); a[:2] = False
    M = np.arange(X + 1, dtype=np.float64)
    for p in primes[primes <= w]:
        p = int(p); a[0::p] = False
        if p == 2: M *= 0.5; continue
        M *= (1 - 2 / p); M[0::p] *= (1 - 1 / p) / (1 - 2 / p)
    M[1::2] = 1.0
    return np.rint(conv(a.astype(np.float64))), M
for w in (30, 1000, 3000):
    cnt, M = rough(w); M[0] = 1
    stat("zR%d" % w, (cnt - M) / np.sqrt(M)); del cnt, M
print("done")
