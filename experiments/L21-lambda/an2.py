# L21 analysis 2: OUT-OF-SAMPLE test of the corrected formula.  Formula and constants were fixed BEFORE running this
# file, from an1.out using only k=2,3,5 and dyadic windows up to 6.4e6 (c*=5.1, v0=1 read off by eye):
#   Var y(N)            = (L-c*)^2 + v0,                L = log N
#   Cov(y(N), y(kN))    = -2 Lambda(k)/sqrt(k) * sqrt(S(N)/S(kN)) * (L-c*)
#       sqrt(S(N)/S(kN)) = 1 if p|N or p=2 ; sqrt((p-2)/(p-1)) if p!|N   (k=p^j)
# Out-of-sample: non-dyadic windows disjoint from those used, primes k>=7 (not used), prime powers, strata.
# RUN: tools/run-limited.sh -m 2 python3 experiments/L21-lambda/an2.py      Memory: mmap + index arrays, tiny.
import numpy as np, math
X = 16_000_000; CS = 5.1; V0 = 1.0
y = np.load("experiments/L21-lambda/data/y.npy", mmap_mode="r")
def Y(N): return y[N // 2].astype(float)
def lam(k):
    for p in range(2, k + 1):
        if k % p == 0:
            m = k
            while m % p == 0: m //= p
            return (math.log(p), p) if m == 1 else (0.0, 0)
def stats(Ns, k, B=20):
    a = Y(Ns); b = Y(k * Ns); a = a - a.mean(); b = b - b.mean()
    e = np.linspace(0, len(a), B + 1).astype(int)
    c = np.array([(a[e[i]:e[i+1]] * b[e[i]:e[i+1]]).sum() for i in range(B)]); n = len(a)
    cov = c.sum() / n; jk = (c.sum() - c) / (n - np.diff(e)); se = math.sqrt((B - 1) / B * ((jk - jk.mean())**2).sum())
    return cov, se, a.var(), b.var()
print("== variance, new windows: obs vs (L-5.1)^2+1")
for lo, hi in ((70_000, 100_000), (300_000, 400_000), (1_200_000, 1_600_000), (5_000_000, 6_400_000), (9_000_000, 12_000_000), (12_800_000, 16_000_000)):
    Ns = np.arange(lo, hi, 2); L = math.log((lo + hi) / 2); v = Y(Ns).var()
    print("  [%d,%d) L=%.2f obs=%.2f pred=%.2f  ratio=%.3f" % (lo, hi, L, v, (L - CS)**2 + V0, v / ((L - CS)**2 + V0)))
print("== variance by stratum, [4e6,8e6): should not depend on arithmetic of N")
Ns = np.arange(4_000_000, 8_000_000, 2); L = math.log(6e6)
for nm, sel in (("3|N", Ns % 3 == 0), ("3!|N", Ns % 3 != 0), ("4|N", Ns % 4 == 0), ("N=2 mod 4", Ns % 4 == 2), ("15|N", Ns % 15 == 0), ("(N,105)=1", (Ns % 3 != 0) & (Ns % 5 != 0) & (Ns % 7 != 0)), ("210|N", Ns % 210 == 0)):
    print("  %-10s var=%.2f   pred=%.2f" % (nm, Y(Ns[sel]).var(), (L - CS)**2 + V0))
print("== covariance, new windows / unused k: obs(se) vs pred ; corr obs vs pred")
tests = [(2, 6_400_000, 8_000_000), (3, 3_200_000, 5_333_000), (4, 3_200_000, 4_000_000), (5, 2_000_000, 3_200_000), (7, 1_600_000, 2_285_000),
         (11, 800_000, 1_454_000), (13, 800_000, 1_230_000), (17, 600_000, 941_000), (19, 600_000, 842_000), (23, 400_000, 695_000),
         (29, 400_000, 551_000), (31, 300_000, 516_000), (53, 150_000, 301_000), (59, 150_000, 271_000), (61, 150_000, 262_000), (67, 120_000, 238_000),
         (71, 120_000, 225_000), (73, 120_000, 219_000), (79, 100_000, 202_000), (83, 100_000, 192_000), (89, 100_000, 179_000), (97, 80_000, 164_000),
         (101, 80_000, 158_000), (127, 60_000, 125_000), (8, 1_600_000, 2_000_000), (9, 1_200_000, 1_777_000), (25, 400_000, 640_000), (27, 300_000, 592_000), (49, 200_000, 326_000), (121, 60_000, 132_000)]
for k, lo, hi in tests:
    Ns = np.arange(lo, hi, 2); L = math.log((lo + hi) / 2); l, p = lam(k); s = l / math.sqrt(k)
    strata = [("all", np.ones(len(Ns), bool))] if p == 2 else [("p|N", Ns % p == 0), ("p!|N", Ns % p != 0)]
    for nm, sel in strata:
        loc = 1.0 if (p == 2 or nm == "p|N") else math.sqrt((p - 2) / (p - 1))
        cov, se, va, vb = stats(Ns[sel], k)
        pc = -2 * s * loc * (L - CS); pv = math.sqrt(((L - CS)**2 + V0) * ((L + math.log(k) - CS)**2 + V0))
        print("  k=%3d %-5s [%d,%d) L=%.2f cov=%+7.3f(%.3f) pred=%+7.3f  (obs-pred)/se=%+5.1f  obs/pred=%.3f | corr=%+.4f pred=%+.4f | var(kN)=%.1f pred=%.1f" %
              (k, nm, lo, hi, L, cov, se, pc, (cov - pc) / se, cov / pc, cov / math.sqrt(va * vb), pc / pv, vb, (L + math.log(k) - CS)**2 + V0))
