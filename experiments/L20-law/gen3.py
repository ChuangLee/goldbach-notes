# L20: three out-of-sample worlds for the diagonal law  f_g(a,b) = sum_{x+y=N} G(x)G(y) / sqrt(E_a E_b),  G(x)=g(ax)conj g(bx).
# RUN ONLY AS:  tools/run-limited.sh -m 3 python3 experiments/L20-law/gen3.py experiments/L20-law/data
# Memory: X = 1.6e7, FFT length 2^25: real float64 256 MB, rfft 268 MB (x2 for the cross term), irfft 256 MB,
# plus <= 3 arrays of (X+1) float64 (128 MB each).  Peak about 1.4 GB, cap 3 GB.  Do not raise X.
# Outputs float32 length X+1, all are C(N)/sqrt(N):
#   zMu.npy    g = mu
#   zX5re.npy, zX5im.npy   g = lambda*chi, chi mod 5 of order 4 with chi(2)=i   (C_g complex)
#   zLR30.npy  g = lambda * 1_{30-rough}
import numpy as np, scipy.fft as sf, sys
out = sys.argv[1]; X = 16_000_000; n = 1 << 25
def conv2(u, v=None):
    F = sf.rfft(u, n, workers=2)
    if v is None: F *= F
    else: F *= sf.rfft(v, n, workers=2)
    return sf.irfft(F, n, workers=2)[:X + 1].copy()
Nf = np.arange(X + 1, dtype=np.float64); Nf[0] = 1; sq = np.sqrt(Nf); del Nf
def save(name, C):
    z = np.rint(C) / sq; z[:1000] = 0
    np.save(out + "/" + name + ".npy", z.astype(np.float32)); print(name, "std %.4f" % z[200000::2].std(), flush=True)
s = np.ones(X + 1, bool); s[:2] = False
for i in range(2, int(X ** .5) + 1):
    if s[i]: s[i * i::i] = False
primes = np.nonzero(s)[0]; del s
lam = np.ones(X + 1, np.int8); lam[0] = 0
sqf = np.ones(X + 1, bool); sqf[0] = False
for p in primes:
    q = int(p)
    while q <= X:
        lam[q::q] *= -1; q *= int(p)
    if int(p) * int(p) <= X: sqf[::int(p) * int(p)] = False
save("zMu", conv2((lam * sqf).astype(np.float64))); del sqf
r = np.arange(X + 1) % 5
a = lam * ((r == 1).astype(np.int8) - (r == 4).astype(np.int8))      # lambda * Re chi
b = lam * ((r == 2).astype(np.int8) - (r == 3).astype(np.int8))      # lambda * Im chi
del r
af = a.astype(np.float64); bf = b.astype(np.float64); del a, b
re = conv2(af); re -= conv2(bf); save("zX5re", re); del re
save("zX5im", 2 * conv2(af, bf)); del af, bf
rough = np.ones(X + 1, bool)
for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29): rough[::p] = False
save("zLR30", conv2((lam * rough).astype(np.float64)))
print("done")
