# R42 strip.py -- remove the class-structured (one-body) part of the Goldbach residual, test the remainder for any symmetry.
# RUN: tools/run-limited.sh -m 3 python3 -u experiments/R42/strip.py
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
z = (r - m) / np.sqrt(m); fano_raw = float(z.var()); z = (z - z.mean()) / z.std(); L = len(z)
blocks = np.array_split(np.arange(L), 48); share = {}; v0 = float(z.var())
for q in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 15, 21, 35, 33, 39, 55, 105):
    for b in blocks:
        cl = N[b] % q; mu = np.bincount(cl, weights=z[b], minlength=q) / np.maximum(np.bincount(cl, minlength=q), 1); z[b] -= mu[cl]
    v = float(z.var()); share[q] = round(v0 - v, 5); v0 = v
rem = v0; z /= z.std()
P = np.abs(np.fft.rfft(z)) ** 2 / L; P = P[1:]; top = np.argsort(P)[-6:][::-1] + 1
cor = lambda a, b: float(np.mean(a * b)); idx = {int(v): i for i, v in enumerate(N)}
def dil(cn, cd=1):
    a = [i for i, v in enumerate(N) if (v * cn) % (2 * cd) == 0 and (v * cn // cd) in idx]; b = [idx[int(N[i]) * cn // cd] for i in a]
    return dict(n=len(a), corr=cor(z[a], z[b]), se=1 / math.sqrt(len(a)))
sh = {h: cor(z[:-h], z[h:]) for h in (1, 2, 3, 4, 5, 6, 15, 105, 1155, 15015, 1000, 65536)}
out = dict(X=X, n=L, fano_raw=fano_raw, share_removed=share, structured_total=1 - rem, fano_two_body=fano_raw * rem, se=1 / math.sqrt(L),
           shift=sh, dilation={"2": dil(2), "3": dil(3), "3/2": dil(3, 2), "5/3": dil(5, 3)},
           spectrum=dict(max=float(P.max()), white_expect_max=float(math.log(len(P)) + 0.5772), top=[[float(k / L), float(P[k - 1])] for k in top],
                         frac_above_10=float(np.mean(P > 10)), white_above_10=math.exp(-10)),
           moments={k: float(np.mean(z ** k)) for k in (3, 4, 6, 8)}, min=float(z.min()), max=float(z.max()), gauss_max=math.sqrt(2 * math.log(L)))
print(json.dumps(out)); json.dump(out, open(os.path.dirname(os.path.abspath(__file__)) + "/strip.json", "w"), indent=1)
