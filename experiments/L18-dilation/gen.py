# L18 (rerun, memory-safe): standardized Goldbach deviations z(N) for N <= X = 1.6e7, five "worlds".
# RUN ONLY AS:  tools/run-limited.sh -m 3 python3 experiments/L18-dilation/gen.py <outdir>
# Memory estimate: FFT length 2^25; one real float64 array = 256 MB, its rfft = 256 MB, irfft output = 256 MB;
# plus a handful of (X+1)-long float64 arrays (128 MB each).  Peak about 1.3 GB.  (The first version used
# X = 6.4e7 / 2^27 points and was OOM-killed at 6.4 GB; do not raise X here.)
# Outputs (float32, length X+1), z = (count - mean)/sqrt(mean):
#   zP.npy   primes: ordered r(N)=#{(p,q): p+q=N}, mean S(N)J(N), J = sum_{m=2}^{N-2} 1/(log m log(N-m)),
#            S(N) = 2 C2 prod_{p|N,p>2}(p-1)/(p-2)
#   zPB.npy  same with the Riemann correction: mean S J - 2 S J / sqrt(N)   (density (1 - 1/sqrt m)/log m, L17 mode B)
#   zCG.npy  Cramer-Granville random set: n coprime to 30030 kept independently w.p. (30030/5760)/log n; mean = conv of probs
#   zCGq.npy same set, quadratic part only (linear term in t-p removed)
#   zR100.npy, zR300.npy   deterministic w-rough numbers (no prime factor <= w), mean N prod_{p<=w}(1-rho_p(N)/p)
#   zSH100.npy, zSH1000.npy  shifted sieve: odd a with a != c_p mod p for 3<=p<=w, c_p random; mean (N) prod (1-rho_p(N-2c_p)/p)
import numpy as np, scipy.fft as sf, sys, math
out = sys.argv[1]; X = 16_000_000
n = 1 << 25
def conv(v):
    F = sf.rfft(v, n, workers=2); F *= F
    return sf.irfft(F, n, workers=2)[:X + 1].copy()
def save(name, cnt, mean):
    with np.errstate(divide='ignore', invalid='ignore'):
        z = (cnt - mean) / np.sqrt(mean)
    z[:1000] = 0
    np.save(out + "/" + name + ".npy", z.astype(np.float32))
    print(name, "mean z %.4f std z %.4f (N in [2e5,X])" % (z[200000::2].mean(), z[200000::2].std()), flush=True)

s = np.ones(X + 1, bool); s[:2] = False
for i in range(2, int(X ** .5) + 1):
    if s[i]: s[i * i::i] = False
primes = np.nonzero(s)[0]
r = np.rint(conv(s.astype(np.float64)))
lg = np.zeros(X + 1); lg[2:] = np.log(np.arange(2, X + 1, dtype=np.float64))
L = np.zeros(X + 1); L[2:] = 1 / lg[2:]
J = conv(L)
S = np.full(X + 1, 2 * 0.66016181584686957393)
for p in primes:
    if p > 2: S[p::p] *= (p - 1) / (p - 2)
m = S * J
save("zP", r, m)
Nf = np.arange(X + 1, dtype=np.float64); Nf[0] = 1
save("zPB", r, m - 2 * m / np.sqrt(Nf))
del r, m, S, J, Nf

rng = np.random.default_rng(18)
c = np.ones(X + 1, bool)
for p in (2, 3, 5, 7, 11, 13): c[::p] = False
pr = np.minimum(1, (30030 / 5760) * L) * c
t = rng.random(X + 1) < pr
def conv2(u, v):
    F = sf.rfft(u, n, workers=2); F *= sf.rfft(v, n, workers=2)
    return sf.irfft(F, n, workers=2)[:X + 1].copy()
tf = t.astype(np.float64); mCG = conv(pr)
save("zCG", np.rint(conv(tf)), mCG)
# quadratic part only: sum (t-p)(a)(t-p)(N-a) = conv(t,t) - 2 conv(t,p) + conv(p,p); removes the linear (global-count) term
np.save(out + "/zCGq.npy", ((conv(tf) - 2 * conv2(tf, pr) + mCG) / np.sqrt(np.maximum(mCG, 1))).astype(np.float32))
del tf, mCG
del pr, t, c, L, lg

def rough(w, shift):
    a = np.ones(X + 1, bool); a[:2] = False
    M = np.arange(X + 1, dtype=np.float64)
    for p in primes[primes <= w]:
        p = int(p)
        cp = int(rng.integers(0, p)) if (shift and p > 2) else (1 if (shift and p == 2) else 0)
        if shift and p == 2: a[0::2] = False            # keep odd a: removed class 0, N even has rho=1
        else: a[cp % p::p] = False
        if p == 2: M *= 0.5; continue
        M *= (1 - 2 / p)
        M[(2 * cp) % p::p] *= (1 - 1 / p) / (1 - 2 / p)   # N = 2 c_p mod p: the two forbidden classes coincide
    M[1::2] = 1.0   # odd N unused
    return np.rint(conv(a.astype(np.float64))), M
for w, sh, name in ((100, False, "zR100"), (300, False, "zR300"), (100, True, "zSH100"), (1000, True, "zSH1000")):
    cnt, M = rough(w, sh); save(name, cnt, M); del cnt, M
print("done", len(primes))
