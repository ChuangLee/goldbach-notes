# L20 analysis of the out-of-sample worlds.  RUN: tools/run-limited.sh -m 2 python3 experiments/L20-law/analyze3.py
# Memory: mmap float32 tables (64 MB each) + index arrays <= 4e5 entries.
# Predictions (diagonal law, written BEFORE the data were looked at; see notes/51):
#   mu:        E z(N)z(kN) = 2 Num_k(N)/sqrt(k),  E z(N)^2 = 2 S(N),  with local densities
#              S(N)   = prod_q (1 - rho_{q^2}(N)/q^2)          (rho = 1 if q^2 | N else 2)
#              Num_k(N) = mu(k)^2 * prod_{q | k}(1 - rho_q(N)/q) * prod_{q !| k}(1 - rho_{q^2}(N)/q^2)
#   lambda*chi5 (complex):  E[C(kN) conj C(N)] / sqrt(E|C(kN)|^2 E|C(N)|^2) = chi(k)^2/sqrt(k)   (5 !| k)
#   lambda*1_{30-rough}:    f(k) = 0 if k has a prime factor <= 29;  = 1/sqrt(k) for k prime > 30
import numpy as np, math
X = 16_000_000; q = 30030; D = "experiments/L20-law/data/"
PR = [p for p in range(2, 200) if all(p % d for d in range(2, int(p**.5) + 1))]
def jkc(x1, y1, x2, y2, B=20):   # hermitian correlation of complex series (x1+iy1) = at kN, (x2+iy2) = at N
    e = np.linspace(0, len(x1), B + 1).astype(int)
    def blk(u): return np.array([u[e[i]:e[i+1]].sum() for i in range(B)])
    cr = blk(x1 * x2 + y1 * y2); ci = blk(y1 * x2 - x1 * y2); v1 = blk(x1**2 + y1**2); v2 = blk(x2**2 + y2**2)
    full = complex(cr.sum(), ci.sum()) / math.sqrt(v1.sum() * v2.sum())
    j = (cr.sum() - cr) / np.sqrt((v1.sum() - v1) * (v2.sum() - v2))
    return full, math.sqrt((B - 1) / B * ((j - j.mean()) ** 2).sum())
def dm(idx, v):
    c = idx % q; s = np.bincount(c, weights=v, minlength=q); n = np.bincount(c, minlength=q)
    return v - s[c] / np.maximum(n[c], 1)
def col(z, idx): return dm(idx, z[idx].astype(float))
def fac(k):
    out = {}; 
    for p in PR:
        while k % p == 0: out[p] = out.get(p, 0) + 1; k //= p
    return out
def S_mu(N):          # density of squarefree pairs, vectorised over N
    s = np.ones(len(N))
    for p in PR: s *= np.where(N % (p * p) == 0, 1 - 1 / p**2, 1 - 2 / p**2)
    return s
def pred_mu(Ns, k):
    fk = fac(k)
    if any(e > 1 for e in fk.values()): return 0.0
    num = np.ones(len(Ns))
    for p in PR:
        if p in fk: num *= np.where(Ns % p == 0, 1 - 1 / p, 1 - 2 / p)
        else: num *= np.where(Ns % (p * p) == 0, 1 - 1 / p**2, 1 - 2 / p**2)
    return num.sum() / math.sqrt(k) / math.sqrt(S_mu(Ns).sum() * S_mu(k * Ns).sum())
chi = {1: 1, 2: 1j, 3: -1j, 4: -1, 0: 0}
zmu = np.load(D + "zMu.npy", mmap_mode="r"); zre = np.load(D + "zX5re.npy", mmap_mode="r"); zim = np.load(D + "zX5im.npy", mmap_mode="r")
zlr = np.load(D + "zLR30.npy", mmap_mode="r"); zero = None
for lo, hi in ((200_000, 400_000), (400_000, 800_000)):
    Ns = np.arange(lo, hi + 1, 2); print("\n=== window [%d,%d]" % (lo, hi))
    print(" mu world:        k: measured(err) | predicted")
    for k in (2, 3, 5, 7, 11, 13, 4, 8, 9, 6, 10, 15, 30, 12, 18):
        if k * hi > X: continue
        x = col(zmu, k * Ns); y = col(zmu, Ns); c, e = jkc(x, 0 * x, y, 0 * y)
        print("   k=%2d  %+.4f(%.0f) | %+.4f" % (k, c.real, 1000 * e, pred_mu(Ns, k)))
    for name, sel in (("N=2 mod 4", Ns % 4 == 2), ("4|N", Ns % 4 == 0), ("3!|N", Ns % 3 != 0), ("3|N,9!|N", (Ns % 3 == 0) & (Ns % 9 != 0)), ("9|N", Ns % 9 == 0)):
        k = 2 if "4" in name else 3; M = Ns[sel]
        x = col(zmu, k * M); y = col(zmu, M); c, e = jkc(x, 0 * x, y, 0 * y)
        print("   stratum %-9s k=%d  %+.4f(%.0f) | %+.4f" % (name, k, c.real, 1000 * e, pred_mu(M, k)))
    print(" lambda*chi5 (complex C): k: Re(err) Im | predicted chi(k)^2/sqrt(k)")
    for k in (2, 3, 4, 6, 7, 8, 9, 11, 12, 13, 5, 10):
        if k * hi > X: continue
        c, e = jkc(col(zre, k * Ns), col(zim, k * Ns), col(zre, Ns), col(zim, Ns))
        print("   k=%2d  %+.4f(%.0f) %+.4f | %+.4f" % (k, c.real, 1000 * e, c.imag, (chi[k % 5] ** 2).real / math.sqrt(k)))
    print(" lambda*1_{30-rough}: k: measured(err) | predicted")
    for k in (2, 3, 5, 7, 4, 6, 31, 37, 961 // 31):
        if k * hi > X: continue
        x = col(zlr, k * Ns); y = col(zlr, Ns); c, e = jkc(x, 0 * x, y, 0 * y)
        print("   k=%2d  %+.4f(%.0f) | %+.4f" % (k, c.real, 1000 * e, 0.0 if k < 30 else 1 / math.sqrt(k)))
