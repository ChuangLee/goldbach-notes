# R42 dil.py -- dilation covariance of the Goldbach residual: corr(z(N), z(cN)) for integer and rational c.
# Prediction (Landau-type resonance of the one-body part): proportional to -Lambda(c)/sqrt(c) for integer c, zero otherwise.
# RUN: tools/run-limited.sh -m 3 python3 -u experiments/R42/dil.py
import numpy as np, json, os, math
LOGX = int(os.environ.get("LOGX", 22)); X = 1 << LOGX; z0 = int(X ** .5) + 1
sv = np.ones(X + 1, bool); sv[:2] = False
for i in range(2, z0 + 1):
    if sv[i]: sv[i * i::i] = False
n = 2 * X + 2; f = np.fft.rfft(sv.astype(np.float64), n); r = np.rint(np.fft.irfft(f * f, n)); del f
lo = X // 32; N = np.arange(lo, X + 1, 2); r = r[N].copy()
w = np.zeros(X + 1); w[2:] = 1 / np.log(np.arange(2, X + 1)); f = np.fft.rfft(w, n); J = np.fft.irfft(f * f, n)[N].copy(); del f, w
S = np.ones(len(N))
for p in np.flatnonzero(sv[: z0 + 1])[1:]: S[N % p == 0] *= (p - 1) / (p - 2)
m0 = S * J; z = np.empty(len(N)); edges = np.unique(np.searchsorted(N, np.exp(np.linspace(math.log(lo), math.log(X + 1), 161))))
for a, b in zip(edges[:-1], edges[1:]):                       # per log-block: one scale coefficient, then standardize
    c = (r[a:b] * m0[a:b]).sum() / (m0[a:b] ** 2).sum(); zz = (r[a:b] - c * m0[a:b]) / np.sqrt(c * m0[a:b]); z[a:b] = (zz - zz.mean()) / zz.std()
def corr(cn, cd):
    i = np.arange(len(N)); v = N.astype(np.int64) * cn
    ok = (v % (2 * cd) == 0) & (v // cd <= X); i = i[ok]; j = (v[ok] // cd - lo) // 2
    return dict(n=int(len(i)), corr=float(np.mean(z[i] * z[j])), se=float(1 / math.sqrt(len(i))))
def vm(c):
    for p in (2, 3, 5, 7, 11, 13):
        k = c
        while k % p == 0: k //= p
        if k == 1 and c > 1: return math.log(p)
    return 0.0
out = {}
for c in (2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 15, 16):
    d = corr(c, 1); d["pred_shape"] = -vm(c) / math.sqrt(c); out[str(c)] = d; print(c, json.dumps(d), flush=True)
for cn, cd in ((3, 2), (4, 3), (5, 2), (5, 3), (5, 4), (7, 2), (7, 3), (9, 2), (9, 4), (8, 3)):
    d = corr(cn, cd); out[f"{cn}/{cd}"] = d; print(f"{cn}/{cd}", json.dumps(d), flush=True)
xs = np.array([out[str(c)]["pred_shape"] for c in (2, 3, 4, 5, 7, 8, 9, 11, 13, 16)]); ys = np.array([out[str(c)]["corr"] for c in (2, 3, 4, 5, 7, 8, 9, 11, 13, 16)])
k = float((xs * ys).sum() / (xs * xs).sum()); out["fit"] = dict(slope=k, R2=float(1 - ((ys - k * xs) ** 2).sum() / (ys ** 2).sum()))
print(json.dumps(out["fit"])); json.dump(out, open(os.path.dirname(os.path.abspath(__file__)) + ("/dil.json" if LOGX == 22 else f"/dil-{LOGX}.json"), "w"), indent=1)
