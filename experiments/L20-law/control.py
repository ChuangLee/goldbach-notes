# L20 control: is the positive correlation in the (mu or lambda)*1_{30-rough} worlds dilation-specific?
# RUN: tools/run-limited.sh -m 2 python3 experiments/L20-law/control.py     (mmap only, tiny)
import numpy as np, math
q = 30030; D = "experiments/L20-law/data/"
def dm(idx, v):
    c = idx % q; s = np.bincount(c, weights=v, minlength=q); m = np.bincount(c, minlength=q)
    return v - s[c] / np.maximum(m[c], 1)
def corr(x, y): return (x * y).sum() / math.sqrt((x * x).sum() * (y * y).sum())
Ns = np.arange(400_000, 800_001, 2)
for name in ("zMR30", "zLR30", "zMu", "zX5re"):
    z = np.load(D + name + ".npy", mmap_mode="r"); y = dm(Ns, z[Ns].astype(float))
    print(name, "window mean %.4f std %.4f" % (z[Ns].mean(), z[Ns].std()))
    for k in (1, 2, 3):
        row = []
        for sh in (0, 2, 30030, 2 * 30030, 510510, 1021020):
            if k == 1 and sh == 0: continue
            idx = k * Ns + sh; row.append("sh=%d:%+.3f" % (sh, corr(dm(idx, z[idx].astype(float)), y)))
        print("   k=%d " % k + " ".join(row))
    # by residue of N mod 17 (a prime <=29 not dividing 30030): class means of z
    print("   class means of z by N mod 17:", np.round([z[Ns[Ns % 17 == r]].mean() for r in range(17)], 3)[:6], "...  by N mod 31:", np.round([z[Ns[Ns % 31 == r]].mean() for r in range(3)], 3))
