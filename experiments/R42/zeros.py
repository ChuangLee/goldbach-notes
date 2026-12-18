# R42 zeros.py -- the structured part of the Goldbach residual: twist z(N) by a real character chi(N), average in log-blocks,
# scan A cos(g log N)+B sin(g log N) over g. Peaks should sit at ordinates of zeros of L(s,chi) (one-body, dilation-eigen part).
# Then strip class means mod 3,5,7,11,13 blockwise and re-test whiteness of what is left (two-body part).
# RUN: tools/run-limited.sh -m 3 python3 -u experiments/R42/zeros.py
import numpy as np, json, os, math
X = 1 << 22; z0 = int(X ** .5) + 1
sv = np.ones(X + 1, bool); sv[:2] = False
for i in range(2, z0 + 1):
    if sv[i]: sv[i * i::i] = False
n = 2 * X + 2; f = np.fft.rfft(sv.astype(np.float64), n); r = np.rint(np.fft.irfft(f * f, n)); del f
N = np.arange(X // 64, X + 1, 2); r = r[N].copy()
w = np.zeros(X + 1); w[2:] = 1 / np.log(np.arange(2, X + 1)); f = np.fft.rfft(w, n); J = np.fft.irfft(f * f, n)[N].copy(); del f, w
S = np.ones(len(N))
for p in np.flatnonzero(sv[: z0 + 1])[1:]: S[N % p == 0] *= (p - 1) / (p - 2)
m = S * J; z = (r - m) / np.sqrt(m); lN = np.log(N)
def kron(d, q): return np.array([0] + [1 if pow(a, (q - 1) // 2, q) == 1 else -1 for a in range(1, q)])
chars = {"chi_-3": kron(-3, 3)[N % 3], "chi_5": kron(5, 5)[N % 5], "chi_-7": kron(-7, 7)[N % 7], "chi_-11": kron(-11, 11)[N % 11], "trivial": np.ones(len(N))}
known = {"chi_-3": [8.0397, 11.2492, 15.7046], "chi_5": [6.6485, 9.8314], "chi_-7": [4.4757], "trivial": [14.1347, 21.0220, 25.0109], "chi_-11": []}
nb = 400; edges = np.linspace(lN[0], lN[-1], nb + 1); bi = np.minimum(np.searchsorted(edges, lN, side="right") - 1, nb - 1); tc = (edges[:-1] + edges[1:]) / 2
gs = np.arange(1.0, 30.01, 0.05); out = {}
for name, ch in chars.items():
    y = np.bincount(bi, weights=z * ch, minlength=nb) / np.maximum(np.bincount(bi, weights=np.abs(ch), minlength=nb), 1)
    y = y * np.sqrt(np.exp(tc)) / np.exp(tc / 2)          # (no reweighting: amplitude ~ 1/log N, nearly flat)
    y0 = y - np.polyval(np.polyfit(tc, y, 1), tc); tot = float((y0 ** 2).sum()); R2 = []
    for g in gs:
        A = np.stack([np.cos(g * tc), np.sin(g * tc)], 1); c, res, *_ = np.linalg.lstsq(A, y0, rcond=None); R2.append(1 - float(((y0 - A @ c) ** 2).sum()) / tot)
    R2 = np.array(R2); pk = [i for i in range(1, len(gs) - 1) if R2[i] > R2[i - 1] and R2[i] > R2[i + 1] and R2[i] > 0.08]
    # joint fit with the remembered zeros
    kz = known[name]; jr = None
    if kz:
        A = np.concatenate([np.stack([np.cos(g * tc), np.sin(g * tc)], 1) for g in kz], 1); c, *_ = np.linalg.lstsq(A, y0, rcond=None); jr = 1 - float(((y0 - A @ c) ** 2).sum()) / tot
    out[name] = dict(rms_block_mean=float(np.sqrt((y ** 2).mean())), white_rms=float(1 / math.sqrt(len(N) / nb)), peaks=[[round(float(gs[i]), 2), round(float(R2[i]), 3)] for i in pk],
                     known_zeros=kz, joint_R2_known=jr)
    print(name, json.dumps(out[name]), flush=True)
# strip class means (additive, blockwise in 32 log-blocks) and test what is left, on the top octave
sel = N >= X // 2; zz = z[sel].copy(); NN = N[sel]; zz = (zz - zz.mean()) / zz.std(); L = len(zz)
blocks = np.array_split(np.arange(L), 32); share = {}
v0 = 1.0
for q in (3, 5, 7, 11, 13, 17, 19, 23):
    for b in blocks:
        cl = NN[b] % q; mu = np.bincount(cl, weights=zz[b], minlength=q) / np.maximum(np.bincount(cl, minlength=q), 1); zz[b] -= mu[cl]
    v = float(zz.var()); share[q] = v0 - v; v0 = v
zz /= zz.std()
P = np.abs(np.fft.rfft(zz)) ** 2 / L; P = P[1:]; top = np.argsort(P)[-6:][::-1] + 1
cor = lambda a, b: float(np.mean(a * b)); idx = {int(v): i for i, v in enumerate(NN)}
sh = {h: cor(zz[:-h], zz[h:]) for h in (1, 2, 3, 15, 105, 1155, 15015)}
out["stripped"] = dict(n=L, variance_share_removed_by_class_means=share, remaining_var=v0, spectrum_max=float(P.max()), white_expect_max=float(math.log(len(P)) + 0.5772),
                       top=[[float(k / L), float(P[k - 1])] for k in top], frac_above_10=float(np.mean(P > 10)), white_above_10=math.exp(-10), shift=sh, se=1 / math.sqrt(L),
                       moments={k: float(np.mean(zz ** k)) for k in (3, 4, 6, 8)}, min=float(zz.min()), max=float(zz.max()))
print("stripped", json.dumps(out["stripped"]))
json.dump(out, open(os.path.dirname(os.path.abspath(__file__)) + "/zeros.json", "w"), indent=1)
