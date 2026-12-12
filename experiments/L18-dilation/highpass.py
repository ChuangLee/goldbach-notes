# L18: high-pass version, to remove smooth-in-N drift (needed for the w-rough worlds, whose deviation has a large
# smooth Buchstab-type component).  zh(N) = z(N) - (z(N-q)+z(N+q))/2, q=30030 (same class mod 30030).
# For noise that is uncorrelated between N and N+-q, corr(zh(N),zh(kN)) = f(k)/1.5; the table prints 1.5*corr.
# RUN: tools/run-limited.sh python3 experiments/L18-dilation/highpass.py experiments/L18-dilation/data
import numpy as np, sys, math
d = sys.argv[1]; X = 16_000_000; q = 30030
def jk(x, y, B=20):
    e = np.linspace(0, len(x), B + 1).astype(int)
    a = np.array([[(u[e[i]:e[i+1]] * v[e[i]:e[i+1]]).sum() for i in range(B)] for u, v in ((x, y), (x, x), (y, y))])
    t = a.sum(1); full = t[0] / math.sqrt(t[1] * t[2]); j = (t[0] - a[0]) / np.sqrt((t[1] - a[1]) * (t[2] - a[2]))
    return full, math.sqrt((B - 1) / B * ((j - j.mean()) ** 2).sum())
for w in ["zP", "zCGq", "zSH1000", "zR100", "zR300"]:
    z = np.load(d + "/" + w + ".npy", mmap_mode="r")
    hp = lambda i: z[i].astype(float) - 0.5 * (z[i - q].astype(float) + z[i + q].astype(float))
    print("=== world", w)
    for lo, hi in ((200_000, 400_000), (400_000, 800_000), (800_000, 1_200_000), (2_000_000, 4_000_000)):
        Ns = np.arange(lo, hi + 1, 2); x = hp(Ns); x -= x.mean(); row = []
        for k in (2, 3, 5, 7, 11, 13, 4, 8, 9, 6, 10, 15):
            if k * hi + q > X: continue
            y = hp(k * Ns); y -= y.mean(); c, e = jk(x, y); row.append("%d:%+.3f(%.0f)" % (k, 1.5 * c, 1500 * e))
        y = hp(2 * Ns + 2310); y -= y.mean(); c, e = jk(x, y)
        print(" [%d,%d] std zh %.3f  " % (lo, hi, x.std()) + " ".join(row) + "  | control 2N+2310: %+.3f(%.0f)" % (1.5 * c, 1500 * e))
