# R40 zoo.py -- Goldbach property across a zoo of density-1/log sets, with and without multiplication.
# RUN: tools/run-limited.sh -m 2 python3 experiments/R40/zoo.py   (peak ~200 MB; X=2^20, FFT length 2^22 float64)
import numpy as np, json, math, os
X = 1 << 20
rng = np.random.default_rng(40)

def primes_upto(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i * i::i] = False
    return s

P = primes_upto(X)
small = np.flatnonzero(P[: int(X ** .5) + 1])

def lucky(n):
    a = np.arange(1, n + 1, 2)
    k = 1
    while k < len(a) and a[k] <= len(a):
        a = np.delete(a, np.s_[a[k] - 1::a[k]]); k += 1
    s = np.zeros(n + 1, bool); s[a] = True; return s

def ludic(n):
    a = np.arange(2, n + 1); out = [1]
    while len(a):
        f = a[0]; out.append(int(f)); a = np.delete(a, np.s_[0::f])
    s = np.zeros(n + 1, bool); s[out] = True; return s

def residue_sieve(n, shift):          # remove n = a_l (mod l) for n >= l^2 ; shift(l) -> a_l
    s = np.ones(n + 1, bool); s[0] = False
    for l in small:
        a = shift(int(l)); st = int(l) * int(l); st += (a - st) % l
        s[st::l] = False
    return s

def hawkins(n):
    s = np.zeros(n + 1, bool); y = 1.0; u = rng.random(n + 1)
    for m in range(2, n + 1):
        if u[m] < y: s[m] = True; y *= 1 - 1 / m
    return s

def cramer(n):
    m = np.arange(n + 1); pr = np.zeros(n + 1); pr[3::2] = 2 / np.log(m[3::2])
    return rng.random(n + 1) < pr

def nil(n):                            # structured: odd n with frac(sqrt2 n^2) < 2/log n
    m = np.arange(n + 1, dtype=np.float64); f = np.mod(np.sqrt(2) * np.mod(m * m, 2 ** 40), 1.0)
    s = f < 2 / np.log(np.maximum(m, 3)); s[::2] = False; s[:3] = False; return s

def omega3(n):                         # exactly three prime factors, odd : a lambda=-1 set that is not the primes
    om = np.zeros(n + 1, np.int8); r = np.arange(n + 1)
    for l in np.flatnonzero(P[: n + 1]):
        if l * l > n: break
        q = l
        while q <= n: om[q::q] += 1; q *= l
    # large prime factor: n/prod small part > 1
    rem = np.arange(n + 1, dtype=np.int64)
    for l in small:
        q = int(l)
        while q <= n:
            rem[q::q] //= l; q *= l
    om = om + (rem > 1)
    s = om == 3; s[::2] = False; return s

zoo = {
    "primes": lambda: P.copy(),
    "lucky": lambda: lucky(X),
    "ludic": lambda: ludic(X),
    "res_rand1": lambda: residue_sieve(X, lambda l: int(rng.integers(0, l)) if l > 2 else 0),
    "res_rand2": lambda: residue_sieve(X, lambda l: int(rng.integers(0, l)) if l > 2 else 0),
    "res_one": lambda: residue_sieve(X, lambda l: 1 if l > 2 else 0),          # remove n=1 mod l : shifted primes p+1 flavour
    "hawkins": lambda: hawkins(X),
    "cramer": lambda: cramer(X),
    "nil_sqrt2": lambda: nil(X),
    "omega3_odd": lambda: omega3(X),
}

def analyse(name, s):
    s = s.copy(); s[0] = False
    f = np.fft.rfft(s.astype(np.float64), 2 * X + 2)
    r = np.rint(np.fft.irfft(f * f, 2 * X + 2)).astype(np.int64)[: X + 1]
    cnt = int(s.sum())
    par = int(np.argmax([s[0::2].sum(), s[1::2].sum()]))     # dominant parity of A
    N = np.arange(X + 1)
    tgt = (N % 2 == 0) & (N >= 8)                              # sums of two same-parity elements
    if s[0::2].sum() > 0 and s[1::2].sum() > 0 and min(s[0::2].sum(), s[1::2].sum()) > cnt / 10:
        tgt = N >= 8                                            # both parities present: all N are targets
    win = tgt & (N >= X // 2)
    rw = r[win].astype(np.float64); Nw = N[win]
    zeros = N[tgt & (r == 0)]
    # local-structure harmonics: |mean r(N) e(N a/l)| / mean r over the window, l=3,5,7
    harm = {int(l): float(abs(np.mean(rw * np.exp(2j * np.pi * Nw / l))) / rw.mean()) for l in (3, 5, 7)}
    # residual fluctuation after removing the best multiplicative-in-N local model built from l=3,5,7,11,13
    model = np.ones_like(rw)
    for l in (3, 5, 7, 11, 13):
        cls = Nw % l; m = np.array([rw[cls == c].mean() if (cls == c).any() else 0 for c in range(l)])
        model *= m[cls] / rw.mean()
    model *= rw.mean() / model.mean()
    resid = rw - model
    out = dict(name=name, count=cnt, dens_x_log=cnt * math.log(X) / X, targets=int(win.sum()),
               mean=float(rw.mean()), min=int(rw.min()), min_over_mean=float(rw.min() / rw.mean()),
               n_zero_all=int(len(zeros)), last_zero=int(zeros.max()) if len(zeros) else 0,
               harm=harm, cv_raw=float(rw.std() / rw.mean()), fano_resid=float(resid.var() / rw.mean()),
               first_el=[int(v) for v in np.flatnonzero(s)[:8]])
    return out

res = []
for k, g in zoo.items():
    o = analyse(k, g()); res.append(o)
    print(json.dumps(o))
json.dump(res, open(os.path.dirname(os.path.abspath(__file__)) + "/zoo.json", "w"), indent=1)
