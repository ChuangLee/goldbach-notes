# R45 dipole.py -- where does the information go?  World P' = primes with one member of every Goldbach pair of a chosen N0 swapped
# for the nearest z-rough composite (z = N0^(1/3)).  r_{P'}(N0) = 0.  Measure how visible the swap is through each kind of observable.
# RUN: tools/run-limited.sh -m 2 python3 -u experiments/R45/dipole.py
import numpy as np, json, os, math
rng = np.random.default_rng(3); X = 1 << 20; N0 = X - 2 * 3 * 5 * 7 * 11 * 3 + 2          # a generic even N0 just below X
N0 = 1000000
sv = np.ones(X + 1, bool); sv[:2] = False
for i in range(2, int(X ** .5) + 1):
    if sv[i]: sv[i * i::i] = False
z = int(round(N0 ** (1 / 3))); rough = np.ones(X + 1, bool); rough[:2] = False
for p in np.flatnonzero(sv[: z + 1]): rough[p::p] = False                              # no prime factor <= z (primes <= z excluded too)
rr = rough.copy(); rr[1:N0] &= rough[N0 - 1:0:-1]; fake_pool = rr & ~sv   # c and N0-c both z-rough, c composite
P = sv.copy(); P[N0:] = False; W = P.copy()
pairs = [p for p in np.flatnonzero(P[: N0 // 2 + 1]) if P[N0 - p]]
swaps = 0; dist = []
for p in pairs:
    a = p if rng.random() < 0.5 else N0 - p                                           # the member to remove
    if a <= z: a = N0 - a
    W[a] = False
    for d in range(1, 4000):                                                           # nearest admissible fake
        ok = False
        for c in (a + d, a - d):
            if 2 < c < N0 and fake_pool[c] and not W[c] and not W[N0 - c]: W[c] = True; ok = True; dist.append(d); break
        if ok: break
    swaps += 1
n = 2 * X + 2
def conv(a): f = np.fft.rfft(a.astype(np.float64), n); return np.rint(np.fft.irfft(f * f, n))
def corr(a): f = np.fft.rfft(a.astype(np.float64), n); return np.rint(np.fft.irfft(f * np.conj(f), n))
rP = conv(P); rW = conv(W); ev = np.arange(N0 // 2, N0, 2); ev = ev[ev != N0]
d = (rW - rP)[ev]; sig = np.sqrt(0.5 * rP[ev])                                          # natural sigma of the residual (Fano 0.5)
cP = corr(P); cW = corr(W); h = np.arange(2, 20000, 2); dc = (cW - cP)[h]; sigc = np.sqrt(cP[h])
SP = np.fft.rfft(P.astype(np.float64), n); SW = np.fft.rfft(W.astype(np.float64), n); mid = slice(n // 64, n // 2 - n // 64)
ap = []
for q in (3, 4, 5, 7, 8, 9, 11, 13, 16, 17, 19, 23, 29, 31, 37, 64, 101):
    idx = np.arange(N0); a = np.bincount(idx[P[:N0]] % q, minlength=q); b = np.bincount(idx[W[:N0]] % q, minlength=q); ap.append((q, int(np.abs(a - b).max())))
# short intervals: counts in windows of length H
si = {}
for H in (64, 256, 1024, 4096, 16384):
    a = np.add.reduceat(P[:N0].astype(np.int64), np.arange(0, N0, H)); b = np.add.reduceat(W[:N0].astype(np.int64), np.arange(0, N0, H))
    si[H] = dict(rms_change=float(np.sqrt(((a - b) ** 2).mean())), sqrt_mean=float(np.sqrt(a.mean())))
out = dict(N0=N0, z=z, primes=int(P.sum()), swapped=swaps, frac_swapped=swaps / int(P.sum()), median_swap_distance=float(np.median(dist)), max_swap_distance=int(max(dist)),
           r_true_N0=int(rP[N0]), r_world_N0=int(rW[N0]),
           other_N=dict(rms_change_in_sigma=float(np.sqrt(((d / sig) ** 2).mean())), mean_change_in_sigma=float((d / sig).mean()), max_abs_in_sigma=float(np.abs(d / sig).max()),
                        zero_count_world=int((rW[ev] == 0).sum())),
           differences=dict(rms_change_in_sqrt_count=float(np.sqrt(((dc / sigc) ** 2).mean())), mean=float((dc / sigc).mean())),
           fourier=dict(rms_rel_change_abs_S=float(np.sqrt(((np.abs(SW[mid]) - np.abs(SP[mid])) ** 2).mean() / (np.abs(SP[mid]) ** 2).mean())),
                        rms_rel_change_S=float(np.sqrt((np.abs(SW[mid] - SP[mid]) ** 2).mean() / (np.abs(SP[mid]) ** 2).mean()))),
           progressions=dict(max_class_change=ap, sqrt_x=math.sqrt(N0), grh_tolerance=math.sqrt(N0) * math.log(N0) ** 2),
           short_intervals=si)
print(json.dumps(out)); json.dump(out, open(os.path.dirname(os.path.abspath(__file__)) + "/dipole2.json", "w"), indent=1)
