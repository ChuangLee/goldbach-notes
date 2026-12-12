# L19: w-rough ladder with a locally renormalised mean model (the fixed model N*prod(1-rho_p(N)/p) is off by a smooth
# factor alpha(N) that grows with w; with the raw model the residual alpha-offset times the class factor swamps the signal).
# zQ{w}(N) = (r_w(N) - alpha(N) M(N)) / sqrt(alpha(N) M(N)),  M(N) = N prod_{p<=w}(1-rho_p(N)/p),
# alpha(N) = sum_{|N'-N|<=W, N' even} r_w(N') / sum M(N'),  W = 20000.
# RUN ONLY AS: tools/run-limited.sh -m 3 python3 experiments/L19-worlds/gen_rough2.py experiments/L19-worlds/data
# Memory: as gen.py (FFT 2^25, peak about 1.3 GB, cap 3 GB).
import numpy as np, scipy.fft as sf, sys
out = sys.argv[1]; X = 16_000_000; n = 1 << 25; W = 20000
def conv(v):
    F = sf.rfft(v, n, workers=2); F *= F
    return sf.irfft(F, n, workers=2)[:X + 1].copy()
s = np.ones(X + 1, bool); s[:2] = False
for i in range(2, int(X ** .5) + 1):
    if s[i]: s[i * i::i] = False
primes = np.nonzero(s)[0]; del s
for w in (30, 100, 300, 1000, 3000):
    a = np.ones(X + 1, bool); a[:2] = False
    M = np.arange(X + 1, dtype=np.float64)
    for p in primes[primes <= w]:
        p = int(p); a[0::p] = False
        if p == 2: M *= 0.5; continue
        M *= (1 - 2 / p); M[0::p] *= (1 - 1 / p) / (1 - 2 / p)
    cnt = np.rint(conv(a.astype(np.float64))); del a
    ce = cnt[::2]; Me = M[::2]; h = W // 2
    def mov(v):
        c = np.concatenate(([0.0], np.cumsum(v))); i = np.arange(len(v)); lo = np.maximum(i - h, 0); hi = np.minimum(i + h + 1, len(v))
        return c[hi] - c[lo]
    al = mov(ce) / np.maximum(mov(Me), 1e-9); mm = np.maximum(al * Me, 1e-9)
    z = np.zeros(X + 1, np.float32); z[::2] = (ce - mm) / np.sqrt(mm); z[:1000] = 0
    np.save(out + "/zQ%d.npy" % w, z)
    print("zQ%d alpha(4e5,1e6,4e6,1.6e7)= %.4f %.4f %.4f %.4f  std z %.3f" % (w, al[200000], al[500000], al[2000000], al[-1], z[200000::2].std()), flush=True)
    del cnt, M, z, al, mm
