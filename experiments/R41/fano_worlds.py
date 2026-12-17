# R41 fano_worlds.py -- residual Fano of Goldbach counts after the exact local model, in residue-sieve worlds and Hawkins worlds.
# RUN: tools/run-limited.sh -m 2 python3 experiments/R41/fano_worlds.py
import numpy as np, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
X = 1 << 20; rng = np.random.default_rng(7)
def conv(s, n):
    f = np.fft.rfft(s.astype(float), n); return np.fft.irfft(f * f, n)
def fano(r, model, N):
    t = (N - N.mean()) / N.std(); A = np.stack([model * t ** j for j in range(4)], 1)
    c, *_ = np.linalg.lstsq(A, r, rcond=None); res = r - A @ c
    return float(res.var() / r.mean())
sv = np.ones(1025, bool); sv[:2] = False
for i in range(2, 33):
    if sv[i]: sv[i * i::i] = False
ps = np.flatnonzero(sv); N = np.arange(X // 2, X + 1, 2); out = {"residue": [], "hawkins": [], "cramer": []}
for w in range(4):
    s = np.ones(X + 1, bool); s[0] = False; a = {}
    for l in ps:
        a[l] = 0 if l == 2 else int(rng.integers(0, l)); st = l * l + ((a[l] - l * l) % l); s[st::l] = False
    r = np.rint(conv(s, 2 * X + 2))[N]
    # smooth part: convolution of the survival density 1/prod_{l<=sqrt n}(1-1/l) ~ use the empirical local density of s
    k = 4096; dens = np.convolve(s.astype(float), np.ones(k) / k, "same"); J = conv(dens, 2 * X + 2)[N]
    S = np.ones(len(N))
    for l in ps[1:]: S *= np.where((N - 2 * a[l]) % l == 0, (l - 1) / (l - 2), 1.0)
    out["residue"].append(fano(r, S * J, N)); print("residue", out["residue"][-1], flush=True)
for w in range(3):
    s = np.zeros(X + 1, bool); y = 1.0; u = rng.random(X + 1)
    for m in range(2, X + 1):
        if u[m] < y: s[m] = True; y *= 1 - 1 / m
    N2 = np.arange(X // 2, X + 1); r = np.rint(conv(s, 2 * X + 2))[N2]
    k = 4096; dens = np.convolve(s.astype(float), np.ones(k) / k, "same"); J = conv(dens, 2 * X + 2)[N2]
    out["hawkins"].append(fano(r, J, N2)); print("hawkins", out["hawkins"][-1], flush=True)
for w in range(3):
    m = np.arange(X + 1); pr = np.zeros(X + 1); pr[3::2] = 2 / np.log(m[3::2]); c = rng.random(X + 1) < pr
    r = np.rint(conv(c, 2 * X + 2))[N]; J = conv(pr, 2 * X + 2)[N]
    out["cramer"].append(fano(r, J, N)); print("cramer", out["cramer"][-1], flush=True)
json.dump(out, open(os.path.dirname(os.path.abspath(__file__)) + "/fano_worlds.json", "w"), indent=1)
