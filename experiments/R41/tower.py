# R41 tower.py -- settle bet edcea5: lucky-number Goldbach count = (modulus-tower local factor) x smooth, residual Poisson?
# Compare with primes under Hardy-Littlewood. Fano = Var(r - model)/mean(r); ordered pairs of a Poisson field give 2.
# RUN: tools/run-limited.sh -m 2 python3 experiments/R41/tower.py     (peak ~300 MB)
import numpy as np, json, math, os
X = 1 << 20

def lucky_list(n):
    a = np.arange(1, n + 1, 2); k = 1; steps = []
    while k < len(a) and a[k] <= len(a):
        steps.append(int(a[k])); a = np.delete(a, np.s_[a[k] - 1::a[k]]); k += 1
    return a, steps

def stage(K):                          # periodic stage-K set: apply the first K deletion steps to the odds, exact period
    Ls = [3, 7, 9, 13, 15, 21, 25, 31, 33][:K]
    per, cnt = 2, 1                     # odds: 1 element per period 2
    for L in Ls:
        m = L // math.gcd(cnt, L); per, cnt = per * m, cnt * m; cnt -= cnt // L
    a = np.arange(1, 40 * per, 2)
    for L in Ls: a = np.delete(a, np.s_[L - 1::L])
    a = a[a < 8 * per]
    s0 = np.zeros(per, bool); s0[a[a < per]] = True
    for j in range(1, 8):               # verify periodicity
        t = np.zeros(per, bool); b = a[(a >= j * per) & (a < (j + 1) * per)] - j * per; t[b] = True
        assert (t == s0).all(), (K, j)
    return per, s0

def conv(s, n):
    f = np.fft.rfft(s.astype(float), n); return np.rint(np.fft.irfft(f * f, n))

def fano(r, model, N):                 # allow a smooth cubic correction g(N) to the model, then residual variance / mean
    t = (N - N.mean()) / N.std(); A = np.stack([model * t ** j for j in range(4)], 1)
    c, *_ = np.linalg.lstsq(A, r, rcond=None); res = r - A @ c
    return float(res.var() / r.mean()), float(np.corrcoef(r, A @ c)[0, 1])

out = {}
# ---- lucky
a, steps = lucky_list(X); s = np.zeros(X + 1, bool); s[a] = True
r = conv(s, 2 * X + 2)[: X + 1]; N = np.arange(X // 2, X + 1, 2); rw = r[N]
out["lucky"] = {}
for K in range(0, 8):
    per, s0 = stage(K); c = np.fft.ifft(np.fft.fft(s0.astype(float)) ** 2).real; sig = c / (s0.sum() ** 2 / per)
    f, rho = fano(rw, sig[N % per] * N / np.log(N) ** 2, N)
    out["lucky"][K] = dict(period=per, per_period=int(s0.sum()), fano=f, corr=rho, zero_classes=int((np.rint(c)[::2] == 0).sum()))
    print("lucky", K, out["lucky"][K], flush=True)
# ---- primes
sv = np.ones(X + 1, bool); sv[:2] = False
for i in range(2, 1025):
    if sv[i]: sv[i * i::i] = False
r = conv(sv, 2 * X + 2)[: X + 1]; rw = r[N]
li = conv(np.concatenate([[0, 0], 1 / np.log(np.arange(2, X + 1))]), 2 * X + 2)[: X + 1] if False else None
w = np.zeros(X + 1); w[2:] = 1 / np.log(np.arange(2, X + 1)); f = np.fft.rfft(w, 2 * X + 2); J = np.fft.irfft(f * f, 2 * X + 2)[N]
out["primes"] = {}
S = np.ones(len(N))
ps = np.flatnonzero(sv[:1025]); done = 0
for cut in (2, 3, 7, 13, 31, 101, 1021):
    for p in ps[(ps > done) & (ps <= cut) & (ps > 2)]:
        S *= np.where(N % p == 0, (p - 1) / (p - 2), 1.0)
    done = cut
    f_, rho = fano(rw, S * J, N); out["primes"][cut] = dict(fano=f_, corr=rho); print("primes", cut, out["primes"][cut], flush=True)
# ---- cramer control with the same smooth model
rng = np.random.default_rng(5); m = np.arange(X + 1); pr = np.zeros(X + 1); pr[3::2] = 2 / np.log(m[3::2]); c = rng.random(X + 1) < pr
rw = conv(c, 2 * X + 2)[N]; out["cramer"] = dict(zip(("fano", "corr"), fano(rw, N / np.log(N) ** 2, N))); print("cramer", out["cramer"])
json.dump(out, open(os.path.dirname(os.path.abspath(__file__)) + "/tower.json", "w"), indent=1)
