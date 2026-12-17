# R41 tail.py -- distribution of the standardized Goldbach residual z(N) = (r - model)/sqrt(Fano*model) for primes, X=2^22.
# RUN: tools/run-limited.sh -m 3 python3 experiments/R41/tail.py
import numpy as np, json, os, math
X = 1 << 22; z0 = int(X ** .5) + 1
sv = np.ones(X + 1, bool); sv[:2] = False
for i in range(2, z0 + 1):
    if sv[i]: sv[i * i::i] = False
n = 2 * X + 2; f = np.fft.rfft(sv.astype(np.float64), n); r = np.rint(np.fft.irfft(f * f, n)); del f
N = np.arange(X // 2, X + 1, 2); r = r[N].copy()
w = np.zeros(X + 1); w[2:] = 1 / np.log(np.arange(2, X + 1)); f = np.fft.rfft(w, n); J = np.fft.irfft(f * f, n)[N].copy(); del f, w
S = np.ones(len(N))
for p in np.flatnonzero(sv[: z0 + 1])[1:]: S[N % p == 0] *= (p - 1) / (p - 2)
t = (N - N.mean()) / N.std(); A = np.stack([S * J * t ** j for j in range(4)], 1); c, *_ = np.linalg.lstsq(A, r, rcond=None); m = A @ c
z = (r - m) / np.sqrt(m); F = z.var(); z /= math.sqrt(F)
q = lambda a: float(np.mean(z < a))
from math import erf
out = dict(X=X, n=len(z), fano=float(F), skew=float(np.mean(z ** 3)), exkurt=float(np.mean(z ** 4) - 3), min=float(z.min()), max=float(z.max()),
           gauss_expect_max=float(math.sqrt(2 * math.log(len(z)))), tail_neg={a: [q(-a), 0.5 * (1 - erf(a / math.sqrt(2)))] for a in (2, 3, 4)},
           corr_z_S=float(np.corrcoef(z ** 2, S)[0, 1]),
           fano_by_S={k: float((((r - m) ** 2)[sel]).mean() / m[sel].mean()) for k, sel in (("S<1.2", S < 1.2), ("1.2-2", (S >= 1.2) & (S < 2)), ("S>2", S >= 2))},
           argmin_N=int(N[z.argmin()]), sqrt_mean=float(math.sqrt(m.mean())))
print(json.dumps(out)); json.dump(out, open(os.path.dirname(os.path.abspath(__file__)) + "/tail.json", "w"), indent=1)
