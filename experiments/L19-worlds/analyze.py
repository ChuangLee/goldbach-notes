# L19 analysis.  RUN: tools/run-limited.sh python3 experiments/L19-worlds/analyze.py
# Memory: mmap float32 tables (64 MB each), index arrays <= 4e5 entries.
# g(a,b) = corr over even N in [lo,hi] of z(aN), z(bN);  f(k) = g(1,k).
# modes: "dem"  = subtract class means mod 30030 separately on both samples;
#        "hp"   = high-pass zh(N)=z(N)-(z(N-q)+z(N+q))/2, q=30030, reported as 1.5*corr (L18 convention; the factor 1.5
#                 is exact only if z(N), z(N+-q) are uncorrelated - see proofs/T33-windows-and-shifts.md section 2).
import numpy as np, math, sys
X = 16_000_000; q = 30030
D18 = "experiments/L18-dilation/data/"; D19 = "experiments/L19-worlds/data/"
def jk(x, y, B=20):
    e = np.linspace(0, len(x), B + 1).astype(int)
    a = np.array([[(u[e[i]:e[i+1]] * v[e[i]:e[i+1]]).sum() for i in range(B)] for u, v in ((x, y), (x, x), (y, y))])
    t = a.sum(1); full = t[0] / math.sqrt(t[1] * t[2]); j = (t[0] - a[0]) / np.sqrt((t[1] - a[1]) * (t[2] - a[2]))
    return full, math.sqrt((B - 1) / B * ((j - j.mean()) ** 2).sum())
def dm(idx, v):
    c = idx % q; s = np.bincount(c, weights=v, minlength=q); n = np.bincount(c, minlength=q)
    return v - s[c] / np.maximum(n[c], 1)
def g(z, Ns, a, b, mode):
    if mode == "dem":
        x = dm(a * Ns, z[a * Ns].astype(float)); y = dm(b * Ns, z[b * Ns].astype(float)); c, e = jk(x, y); return c, e
    hp = lambda i: z[i].astype(float) - 0.5 * (z[i - q].astype(float) + z[i + q].astype(float))
    x = hp(a * Ns); x -= x.mean(); y = hp(b * Ns); y -= y.mean(); c, e = jk(x, y); return 1.5 * c, 1.5 * e
KS = [(1, k) for k in (2, 3, 5, 7, 11, 13, 4, 8, 16, 9, 27, 25, 6, 10, 15, 12, 18, 20, 30)]
RAT = [(2, 3), (2, 5), (3, 5), (2, 7), (3, 4), (2, 9), (4, 9), (2, 15), (3, 10), (5, 6)]
def table(name, path, modes, pairs, ranges):
    z = np.load(path, mmap_mode="r"); print("\n=== world", name)
    for lo, hi in ranges:
        Ns = np.arange(lo, hi + 1, 2)
        for mode in modes:
            row = []
            for a, b in pairs:
                if max(a, b) * hi + q > X: continue
                c, e = g(z, Ns, a, b, mode); row.append("%s:%+.3f(%.0f)" % (str(b) if a == 1 else "%d/%d" % (b, a), c, 1000 * e))
            print(" [%d,%d] %s  " % (lo, hi, mode) + " ".join(row))
R1 = [(200_000, 400_000), (400_000, 800_000), (800_000, 1_200_000)]
which = sys.argv[1] if len(sys.argv) > 1 else "all"
if which in ("all", "L"):
    table("Liouville quadratic C(N)/sqrt N", D19 + "zLq.npy", ("dem", "hp"), KS + RAT, R1)
    table("Liouville fake primes (raw count)", D19 + "zLr.npy", ("dem", "hp"), KS, R1[1:2])
if which in ("all", "P"):
    table("primes: ratios g(a,b)=corr(z(aN),z(bN)) and extra k", D18 + "zP.npy", ("dem", "hp"), KS + RAT, R1)
if which in ("all", "R"):
    for w, d in ((30, D19), (100, D18), (300, D18), (1000, D19), (3000, D19)):
        table("rough w=%d" % w, d + "zR%d.npy" % w, ("hp",), KS[:13], R1[1:])
    for w in (30, 100, 300, 1000, 3000):
        table("rough w=%d, locally renormalised mean (zQ)" % w, D19 + "zQ%d.npy" % w, ("dem", "hp"), KS[:13], R1[1:])
    table("primes (hp, for comparison)", D18 + "zP.npy", ("hp",), KS[:13], R1[1:])
