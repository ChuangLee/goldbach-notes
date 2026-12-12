# L18 analysis. RUN: tools/run-limited.sh python3 experiments/L18-dilation/analyze.py experiments/L18-dilation/data
# Memory: one float32 table (64 MB, mmap) at a time + index arrays of <= 1e6 entries.
# f(k) = corr over even N in [lo,hi] of z(N) and z(kN); "dem q" = subtract, separately for the N-sample and the
# kN-sample, the mean over each residue class mod q.  Error = delete-one-block jackknife, 20 contiguous blocks of N.
import numpy as np, sys, math
d = sys.argv[1]; X = 16_000_000
def dm(idx, v, q):
    if q == 0: return v - v.mean()
    c = idx % q; s = np.bincount(c, weights=v, minlength=q); n = np.bincount(c, minlength=q)
    return v - s[c] / np.maximum(n[c], 1)
def corr_jk(x, y, B=20):
    n = len(x); e = np.linspace(0, n, B + 1).astype(int)
    sxy = np.array([(x[e[i]:e[i+1]] * y[e[i]:e[i+1]]).sum() for i in range(B)])
    sxx = np.array([(x[e[i]:e[i+1]] ** 2).sum() for i in range(B)]); syy = np.array([(y[e[i]:e[i+1]] ** 2).sum() for i in range(B)])
    full = sxy.sum() / math.sqrt(sxx.sum() * syy.sum())
    jk = (sxy.sum() - sxy) / np.sqrt((sxx.sum() - sxx) * (syy.sum() - syy))
    return full, math.sqrt((B - 1) / B * ((jk - jk.mean()) ** 2).sum())
def f(z, Ns, k, q, shift=0):
    return corr_jk(dm(Ns, z[Ns].astype(float), q), dm(k * Ns + shift, z[k * Ns + shift].astype(float), q))
KS = [2, 3, 5, 7, 11, 13, 4, 8, 9, 16, 25, 6, 10, 14, 15, 12, 30]
RANGES = [(200_000, 400_000), (400_000, 800_000), (800_000, 1_200_000), (2_000_000, 4_000_000), (4_000_000, 7_900_000)]
worlds = sys.argv[2].split(",") if len(sys.argv) > 2 else ["zP", "zPB", "zCG", "zCGq", "zR100", "zR300", "zSH100", "zSH1000"]
for w in worlds:
    z = np.load(d + "/" + w + ".npy", mmap_mode="r")
    print("\n=== world", w)
    for lo, hi in RANGES:
        Ns = np.arange(lo, hi + 1, 2)
        print(" N in [%d,%d], %d points; std z %.3f" % (lo, hi, len(Ns), z[Ns].std()))
        for q in (0, 2310, 30030):
            row = []
            for k in KS:
                if k * hi > X: continue
                c, e = f(z, Ns, k, q); row.append("%d:%+.3f(%.0f)" % (k, c, 1000 * e))
            print("   dem %5d  " % q + " ".join(row))
        row = []
        for k in KS:
            if k * hi + 2310 > X: continue
            c, e = f(z, Ns, k, 2310, 2310); row.append("%d:%+.3f(%.0f)" % (k, c, 1000 * e))
        print("   control z(N) vs z(kN+2310), dem 2310  " + " ".join(row))
    if w in ("zP", "zSH1000", "zR100"):
        lo, hi = 400_000, 1_200_000; Ns = np.arange(lo, hi + 1, 2)
        print(" strata, N in [%d,%d], dem 30030:" % (lo, hi))
        for p in (3, 5, 7, 11, 13):
            a = f(z, Ns[Ns % p != 0], p, 30030); b = f(z, Ns[Ns % p == 0], p, 30030)
            print("   k=%2d: p∤N %+.3f(%.0f)   p|N %+.3f(%.0f)" % (p, a[0], 1000 * a[1], b[0], 1000 * b[1]))
        for mod in (3, 5):
            print("   k=2 by N mod %d: " % mod + " ".join("%d:%+.3f(%.0f)" % ((c,) + tuple(np.array(f(z, Ns[Ns % mod == c], 2, 30030)) * [1, 1000])) for c in range(mod)))
        print("   k=2 by N mod 4: " + " ".join("%d:%+.3f(%.0f)" % ((c,) + tuple(np.array(f(z, Ns[Ns % 4 == c], 2, 30030)) * [1, 1000])) for c in (0, 2)))
