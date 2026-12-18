# R48 cover0.py -- same as R47 cover.py but one class of every odd prime is forced to be 0 (n must be prime), the other is free (the role of N mod q).
# for every prime q <= z.  Greedy with restarts gives lower bounds.  k=1 is the Jacobsthal problem (known exact values calibrate the greedy),
# k=2 is the Goldbach-type covering; Goldbach needs L_2(z) < z^2.  Also the symmetric version: classes {0, N} mod q with L = N.
# RUN: tools/run-limited.sh -m 1 python3 -u experiments/R48/cover0.py
import numpy as np, json, os, math
rng = np.random.default_rng(5)
def primes_upto(z):
    s = np.ones(z + 1, bool); s[:2] = False
    for i in range(2, int(z ** .5) + 1):
        if s[i]: s[i * i::i] = False
    return [int(p) for p in np.flatnonzero(s)]
def try_cover(L, ps, k, order, noise):
    unc = np.ones(L + 1, bool); unc[0] = False; idx = np.arange(L + 1)
    for q in order:
        if k == 2 and q > 2: unc[0::q] = False
        for _ in range(1):
            c = np.bincount(idx[unc] % q, minlength=q).astype(float)
            if noise: c += rng.random(q) * noise
            a = int(c.argmax()); unc[a::q] = False
            if a == 0: unc[0] = False
        if not unc.any(): return True
    return not unc.any()
def best_L(ps, k, tries=int(os.environ.get("TRIES", 6))):
    def ok(L):
        for t in range(tries):
            order = ps if t % 2 == 0 else ps[::-1]
            if try_cover(L, ps, k, order, 0.0 if t < 2 else 0.9): return True
        return False
    lo, hi = len(ps), 4
    while ok(hi): lo = hi; hi *= 2
    while hi - lo > 1:
        m = (lo + hi) // 2
        if ok(m): lo = m
        else: hi = m
    return lo
known_j = {11: 14, 23: 40, 47: 100, 97: 258, 199: 660}      # Jacobsthal j(p#) for the primorial of primes <= z ; max covered length = j - 1
rows = []
for z in [int(t) for t in os.environ.get("ZS", "11,23,47,97,199,397").split(",")]:
    ps = primes_upto(z); L1 = best_L(ps, 1); L2 = best_L(ps, 2)
    rows.append(dict(z=z, primes=len(ps), L1_greedy=L1, L1_known=(known_j.get(z, 0) - 1) or None, e1=math.log(L1) / math.log(z), L2_greedy=L2, e2=math.log(L2) / math.log(z),
                     L2_over_z2=L2 / z ** 2, L2_over_L1=L2 / L1))
    print(json.dumps(rows[-1]), flush=True)
json.dump(rows, open(os.path.dirname(os.path.abspath(__file__)) + ("/cover.json" if "ZS" not in os.environ else "/cover-big.json"), "w"), indent=1)
