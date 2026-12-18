# R45 price.py -- the price of hiding one Goldbach exception.  For each sieve level z: swap one member of every Goldbach pair of N0
# for the nearest composite c with c and N0-c both z-rough (so every sieve reading at level <= z is respected), and measure what still sees it.
# RUN: tools/run-limited.sh -m 2 python3 -u experiments/R45/price.py
import numpy as np, json, os, math
X = 1 << int(os.environ.get("LOGX", 20)); N0 = int(os.environ.get("N0", 1000000)); n = 2 * X
sv = np.ones(X + 1, bool); sv[:2] = False
for i in range(2, int(X ** .5) + 1):
    if sv[i]: sv[i * i::i] = False
P = sv.copy(); P[N0:] = False
def conv(a): f = np.fft.rfft(a.astype(np.float64), n); return np.rint(np.fft.irfft(f * f, n))
rP = conv(P); ev = np.arange(N0 // 2, N0, 2); ev = ev[ev != N0]; sig = np.sqrt(0.5 * rP[ev]); idx = np.arange(N0)
pairs = [p for p in np.flatnonzero(P[: N0 // 2 + 1]) if P[N0 - p]]
rows = []
for z in [int(t) for t in os.environ.get("ZS", "7,13,23,37,60,100").split(",")]:
    rng = np.random.default_rng(3); rough = np.ones(X + 1, bool); rough[:2] = False
    for p in np.flatnonzero(sv[: z + 1]): rough[p::p] = False
    rr = rough.copy(); rr[1:N0] &= rough[N0 - 1:0:-1]; pool = rr & ~sv; W = P.copy(); fail = 0; dist = []
    for p in pairs:
        a = p if rng.random() < 0.5 else N0 - p
        if a <= z: a = N0 - a
        W[a] = False; ok = False
        for d in range(1, 3000):
            for c in (a + d, a - d):
                if 2 < c < N0 and pool[c] and not W[c] and not W[N0 - c]: W[c] = True; ok = True; dist.append(d); break
            if ok: break
        fail += (not ok)
    rW = conv(W); d = (rW - rP)[ev] / sig
    lo = max(abs(int(a) - int(b)) for q in (3, 5, 7) for a, b in zip(np.bincount(idx[P[:N0]] % q, minlength=q), np.bincount(idx[W[:N0]] % q, minlength=q)))
    qh = [q for q in (11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107) if q > z][:4]
    hi = max(abs(int(a) - int(b)) for q in qh for a, b in zip(np.bincount(idx[P[:N0]] % q, minlength=q), np.bincount(idx[W[:N0]] % q, minlength=q))) if qh else None
    rows.append(dict(z=z, theta=round(math.log(z) / math.log(N0), 3), swaps=len(pairs), failed=int(fail), median_dist=float(np.median(dist)) if dist else None, r_world_N0=int(rW[N0]),
                     other_N_rms_sigma=float(np.sqrt((d ** 2).mean())), other_N_mean_sigma=float(d.mean()), other_N_std_sigma=float(d.std()),
                     class_change_q_le_7=int(lo), class_change_q_above_z=hi, moduli_above_z=qh, sqrt_x=round(math.sqrt(N0))))
    print(json.dumps(rows[-1]), flush=True)
json.dump(rows, open(os.path.dirname(os.path.abspath(__file__)) + ("/price.json" if N0 == 1000000 else f"/price-{N0}.json"), "w"), indent=1)
