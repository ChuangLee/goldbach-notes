# R42 sym.py -- does the Goldbach residual field have any symmetry? z(N) = standardized residual of r(N) (primes, even N in [X/4, X]).
# shift correlations corr(z(N), z(N+2h)), dilation correlations corr(z(N), z(cN)), power spectrum flatness, moments up to 8.
# RUN: tools/run-limited.sh -m 3 python3 -u experiments/R42/sym.py
import numpy as np, json, os, math
X = 1 << 22; z0 = int(X ** .5) + 1
sv = np.ones(X + 1, bool); sv[:2] = False
for i in range(2, z0 + 1):
    if sv[i]: sv[i * i::i] = False
n = 2 * X + 2; f = np.fft.rfft(sv.astype(np.float64), n); r = np.rint(np.fft.irfft(f * f, n)); del f
N = np.arange(X // 4, X + 1, 2); r = r[N].copy()
w = np.zeros(X + 1); w[2:] = 1 / np.log(np.arange(2, X + 1)); f = np.fft.rfft(w, n); J = np.fft.irfft(f * f, n)[N].copy(); del f, w
S = np.ones(len(N))
for p in np.flatnonzero(sv[: z0 + 1])[1:]: S[N % p == 0] *= (p - 1) / (p - 2)
t = (N - N.mean()) / N.std(); A = np.stack([S * J * t ** j for j in range(5)], 1); c, *_ = np.linalg.lstsq(A, r, rcond=None); m = A @ c
z = (r - m) / np.sqrt(m)
# local standardization in 64 blocks so slow drift of the Fano factor does not fake correlations
B = np.array_split(np.arange(len(z)), 64)
for b in B: z[b] = (z[b] - z[b].mean()) / z[b].std()
L = len(z); se = 1 / math.sqrt(L)
cor = lambda a, b: float(np.mean(a * b))
shift = {h: cor(z[:-h], z[h:]) for h in list(range(1, 31)) + [105, 1155, 15015, 1000, 4096, 65536]}       # index shift h = N shift 2h
idx = {int(v): i for i, v in enumerate(N)}
def dil(cn, cd=1):
    a = [i for i, v in enumerate(N) if (v * cn) % (2 * cd) == 0 and (v * cn // cd) in idx]
    b = [idx[int(N[i]) * cn // cd] for i in a]
    return dict(n=len(a), corr=cor(z[a], z[b]), se=1 / math.sqrt(len(a)))
dila = {"2": dil(2), "3": dil(3), "3/2": dil(3, 2), "4": dil(4), "5/3": dil(5, 3)}
# reflection-type: N -> N + q# (shift by primorials is in `shift`); spectrum of z
P = np.abs(np.fft.rfft(z)) ** 2 / L; P = P[1:]
top = np.argsort(P)[-8:][::-1] + 1
spec = dict(mean=float(P.mean()), max=float(P.max()), expect_max_white=float(math.log(len(P)) + 0.5772), top_freqs=[[int(k), float(k / L), float(P[k - 1])] for k in top],
            frac_above_10=float(np.mean(P > 10)), white_expect_above_10=float(math.exp(-10)))
# does z depend on N mod q? variance of class means, q small
cls = {}
for q in (3, 5, 7, 11, 13, 30, 210):
    mm = np.array([z[(N % q) == a].mean() for a in range(q) if ((N % q) == a).any()]); cnt = L / len(mm)
    cls[q] = float((mm ** 2).mean() * cnt)                                       # = 1 for white noise
mom = {k: float(np.mean(z ** k)) for k in (3, 4, 5, 6, 8)}
out = dict(X=X, n=L, se=se, shift=shift, shift_mean_1_30=float(np.mean([shift[h] for h in range(1, 31)])), dilation=dila, spectrum=spec, class_mean_var_ratio=cls,
           moments=mom, gauss_moments={4: 3, 6: 15, 8: 105}, min=float(z.min()), max=float(z.max()))
print(json.dumps(out)); json.dump(out, open(os.path.dirname(os.path.abspath(__file__)) + "/sym.json", "w"), indent=1)
