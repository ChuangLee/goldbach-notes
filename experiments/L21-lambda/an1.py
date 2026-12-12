# L21 analysis 1: Var y, mean y, Cov(y(N),y(kN)) separately, by window and by stratum p|N.
# RUN: tools/run-limited.sh -m 2 python3 experiments/L21-lambda/an1.py
# Memory: mmap float32 (32MB) + index arrays <= 2e6. Tiny.
import numpy as np, math
X = 16_000_000
y = np.load("experiments/L21-lambda/data/y.npy", mmap_mode="r")
def Y(N): return y[N // 2].astype(float)
def lam(k):
    for p in range(2, k + 1):
        if k % p == 0:
            m = k
            while m % p == 0: m //= p
            return (math.log(p), p) if m == 1 else (0.0, 0)
    return (0.0, 0)
def stats(Ns, k, B=20):
    a = Y(Ns); b = Y(k * Ns); a = a - a.mean(); b = b - b.mean()
    e = np.linspace(0, len(a), B + 1).astype(int)
    c = np.array([(a[e[i]:e[i+1]] * b[e[i]:e[i+1]]).sum() for i in range(B)]); n = len(a)
    cov = c.sum() / n; jk = (c.sum() - c) / (n - np.diff(e)); se = math.sqrt((B - 1) / B * ((jk - jk.mean())**2).sum())
    return cov, se, a.var(), b.var()
print("# window  logN  mean(y)  Var(y)  Var/log^2  Var/(log N)  ")
for j in range(0, 8):
    lo = 50_000 * 2**j; Ns = np.arange(lo, 2 * lo, 2); a = Y(Ns); L = math.log(lo * 1.5)
    print("[%8d,%8d) L=%.2f mean=%+.3f var=%.2f var/L^2=%.4f var/L=%.3f" % (lo, 2 * lo, L, a.mean(), a.var(), a.var() / L**2, a.var() / L))
KS = [2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,4,8,16,32,9,27,25,49,6,10,12,14,15,21]
print("\n# per window: k  cov(se)  cov*sqrt(k)/Lam   corr   [strata p|N / p!|N: cov*sqrt(k)/Lam, corr]")
for j in range(0, 7):
    lo = 50_000 * 2**j; hi = 2 * lo; Ns = np.arange(lo, hi, 2); L = math.log(lo * 1.5)
    print("\n[%d,%d) L=%.2f" % (lo, hi, L))
    for k in KS:
        if k * hi > X: continue
        l, p = lam(k); s = l / math.sqrt(k)
        cov, se, va, vb = stats(Ns, k)
        line = "  k=%2d cov=%+8.3f(%.3f) corr=%+.4f" % (k, cov, se, cov / math.sqrt(va * vb))
        if s:
            line += "  cov*sqrtk/Lam=%+7.3f" % (cov / s)
            if p > 2:
                for nm, sel in (("p|N", Ns % p == 0), ("p!|N", Ns % p != 0)):
                    c2, s2, v1, v2 = stats(Ns[sel], k)
                    line += "  %s: %+7.3f(%.2f) corr=%+.4f" % (nm, c2 / s, s2 / s, c2 / math.sqrt(v1 * v2))
        print(line)
