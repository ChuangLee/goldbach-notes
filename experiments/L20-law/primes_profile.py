# L20: prime world, test of the shape f(k) = -c(N) * Lambda(k)/sqrt(k).
# RUN: tools/run-limited.sh -m 2 python3 experiments/L20-law/primes_profile.py
# Memory: mmap of one float32 table (64 MB) + index arrays <= 1e6 entries.  Tiny.
import numpy as np, math, sys
sys.path.insert(0, "experiments/L19-worlds")
X = 16_000_000; q = 30030
z = np.load("experiments/L18-dilation/data/zP.npy", mmap_mode="r")
def jk(x, y, B=20):
    e = np.linspace(0, len(x), B + 1).astype(int)
    a = np.array([[(u[e[i]:e[i+1]] * v[e[i]:e[i+1]]).sum() for i in range(B)] for u, v in ((x, y), (x, x), (y, y))])
    t = a.sum(1); full = t[0] / math.sqrt(t[1] * t[2]); j = (t[0] - a[0]) / np.sqrt((t[1] - a[1]) * (t[2] - a[2]))
    return full, math.sqrt((B - 1) / B * ((j - j.mean()) ** 2).sum())
def dm(idx, v):
    c = idx % q; s = np.bincount(c, weights=v, minlength=q); n = np.bincount(c, minlength=q)
    return v - s[c] / np.maximum(n[c], 1)
def f(Ns, k):
    x = dm(Ns, z[Ns].astype(float)); y = dm(k * Ns, z[k * Ns].astype(float)); return jk(x, y)
def mangoldt(k):
    for p in range(2, k + 1):
        if k % p == 0:
            m = k
            while m % p == 0: m //= p
            return math.log(p) if m == 1 else 0.0
    return 0.0
KS = [2,3,5,7,11,13,17,19,23,29,31,4,8,16,32,9,27,25,49,6,10,12,14,15,18,20,21,30]
for lo, hi in ((100_000,200_000),(200_000,400_000),(400_000,800_000),(800_000,1_600_000),(1_600_000,3_200_000),(3_200_000,6_400_000)):
    Ns = np.arange(lo, hi + 1, 2); rows = []; num = den = 0.0
    for k in KS:
        if k * hi > X: continue
        c, e = f(Ns, k); s = mangoldt(k) / math.sqrt(k)
        rows.append((k, c, e, s))
        if s > 0 and k % 2 == 1: num += c * s / e**2; den += s * s / e**2
    cfit = -num / den if den else float("nan")
    Lm = math.log(math.sqrt(lo * hi))
    print("\n[%d,%d] logN=%.2f  fit on odd prime powers: c=%.4f  c*logN=%.3f  1/c=%.2f" % (lo, hi, Lm, cfit, cfit * Lm, 1 / cfit if cfit else 0))
    for k, c, e, s in rows:
        print("  k=%2d f=%+.4f(%.0f)  -c*Lam/sqrt(k)=%+.4f  ratio f/(Lam/sqrt k)=%s" % (k, c, 1000 * e, -cfit * s, ("%.3f" % (-c / s)) if s else "  -  "))
# strata p | N vs p !| N for k = p
print("\nstrata (window [4e5,8e5]):")
Ns = np.arange(400_000, 800_001, 2)
for p in (3, 5, 7, 11, 13):
    a = f(Ns[Ns % p == 0], p); b = f(Ns[Ns % p != 0], p)
    print("  p=%d  p|N: %+.4f(%.0f)   p!|N: %+.4f(%.0f)" % (p, a[0], 1000 * a[1], b[0], 1000 * b[1]))
