# R41 scale.py -- residual Fano of prime Goldbach counts after full Hardy-Littlewood, versus scale X.
# baseline: bilinear Poisson part 2(1-p)^2 with p = 2/log X (odd density).
# RUN: tools/run-limited.sh -m 3 python3 experiments/R41/scale.py      (X=2^23: five float64 arrays of 2^24 = 0.7 GB)
import numpy as np, json, os, math
def run(X):
    z = int(X ** .5) + 1
    sv = np.ones(X + 1, bool); sv[:2] = False
    for i in range(2, z + 1):
        if sv[i]: sv[i * i::i] = False
    n = 2 * X + 2
    f = np.fft.rfft(sv.astype(np.float64), n); r = np.rint(np.fft.irfft(f * f, n)); del f
    N = np.arange(X // 2, X + 1, 2); r = r[N].copy()
    w = np.zeros(X + 1); w[2:] = 1 / np.log(np.arange(2, X + 1)); f = np.fft.rfft(w, n); J = np.fft.irfft(f * f, n)[N].copy(); del f, w
    S = np.ones(len(N))
    for p in np.flatnonzero(sv[: z + 1])[1:]:
        S[(-(X // 2) % p + (p if p % 2 else 0)) % p // 1::1][:0]  # no-op placeholder
        idx = np.flatnonzero(N % p == 0) if p < 2000 else None
        if idx is None:
            first = (-N[0]) % p; first = first if first % 2 == 0 else first + p; idx = np.arange(first // 2, len(N), p)
        S[idx] *= (p - 1) / (p - 2)
    out = {}
    for halves, sl in (("all", slice(None)),):
        t = (N - N.mean()) / N.std(); A = np.stack([S * J * t ** j for j in range(4)], 1)
        c, *_ = np.linalg.lstsq(A, r, rcond=None); res = r - A @ c
        p = 2 / math.log(X)
        out = dict(X=X, mean=float(r.mean()), fano=float(res.var() / r.mean()), fano_nofit=float((r - S * J * 1.3203236316).var() / r.mean()),
                   poisson_bilinear=2 * (1 - p) ** 2, ratio=float(res.var() / r.mean() / (2 * (1 - p) ** 2)),
                   resid_over_sqrtN_log2=float(res.std() * math.log(X) ** 2 / math.sqrt(X)), c0=float(c[0]))
    return out
rows = []
for e in (14, 16, 18, 20, 22, 23):
    rows.append(run(1 << e)); print(json.dumps(rows[-1]), flush=True)
json.dump(rows, open(os.path.dirname(os.path.abspath(__file__)) + "/scale.json", "w"), indent=1)
