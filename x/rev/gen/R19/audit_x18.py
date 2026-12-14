"""R19 [A]. Numerical audit of B's X18 readings (SHmid, Y_H identity, hinge J_D) on real primes
and two fake sources.  Run: tools/run-limited.sh -m 3 python3 x/rev/gen/R19/audit_x18.py N [N ...]
Worlds: real = log p on primes p in I=(N/4,N/3];
        del  = log p * 1[N-p composite], renormalised to the same total mass (prime rows deleted);
        par  = log p * (1+lambda(N-p))  (Liouville parity world, N-p never prime, Type-I marginals kept).
"""
import json, math, os, sys
import numpy as np

C2 = 0.6601618158468696
HERE = os.path.dirname(os.path.abspath(__file__))


def spf_sieve(n):
    spf = np.zeros(n + 1, dtype=np.int32)
    for p in range(2, int(n ** 0.5) + 1):
        if spf[p] == 0:
            v = spf[p * p::p]
            v[v == 0] = p
    return spf  # 0 means prime (or <2)


def singular(N, spf):
    s, m = 2 * C2, N
    seen = set()
    while m > 1:
        p = int(spf[m]) or m
        if p > 2 and p not in seen:
            s *= (p - 1) / (p - 2)
        seen.add(p)
        m //= p
    return s


def factor_rows(n, spf):
    """n int64 array -> (omega, squarefree flag, logs matrix padded with 0, Omega)."""
    m = n.copy()
    cols, last = [], np.zeros_like(n)
    sf = np.ones(n.shape, bool)
    Om = np.zeros(n.shape, np.int16)
    while True:
        act = m > 1
        if not act.any():
            break
        p = np.where(act, spf[m], 1).astype(np.int64)
        p = np.where(act & (p == 0), m, p)
        sf &= ~(act & (p == last))
        cols.append(np.where(act, np.log(p), 0.0))
        Om += act
        last = np.where(act, p, last)
        m = m // p
    return Om, sf, np.stack(cols, 1)


def chi(x):
    """smooth switch: 0 for x<=1, 1 for x>=2."""
    y = np.clip(x - 1.0, 0.0, 1.0)
    with np.errstate(divide="ignore", over="ignore"):
        a = np.where(y > 0, np.exp(-1.0 / np.maximum(y, 1e-300)), 0.0)
        b = np.where(y < 1, np.exp(-1.0 / np.maximum(1 - y, 1e-300)), 0.0)
    return a / (a + b)


def subsets(lg):
    """yield (sign, log d) over all squarefree divisors, lg: rows x k."""
    k = lg.shape[1]
    for mask in range(1 << k):
        bits = [(mask >> i) & 1 for i in range(k)]
        yield (-1) ** sum(bits), lg @ np.array(bits, float)


def source(N, spf):
    lo, hi = N // 4, N // 3
    cand = np.arange(lo + 1, hi + 1, dtype=np.int64)
    p = cand[(spf[cand] == 0) & (cand > 1)]
    n = N - p
    Om, sf, lg = factor_rows(n, spf)
    return p, n, Om, sf, lg


def run(N, spf):
    L = math.log(N)
    S = singular(N, spf)
    X = N / 12.0
    p, n, Om, sf, lg = source(N, spf)
    lp, ln = np.log(p), np.log(n)
    lam = np.where(Om % 2 == 0, 1.0, -1.0)
    isprime = Om == 1
    w = {"real": lp.copy(),
         "del": lp * (~isprime) * (lp.sum() / lp[~isprime].sum()),
         "par": lp * (1 + lam)}
    u = {k: v / lp for k, v in w.items()}          # unweighted versions (no log p)
    Hs = {"1": 1.0, "2": 2.0, "4": 4.0, "L/16": L / 16, "L/8": L / 8}
    etas = [0.05, 0.1, 0.15, 0.2]
    R = len(p)
    Rrow = {h: np.zeros(R) for h in Hs}
    Yrow = {h: np.zeros(R) for h in Hs}
    Orow = {h: np.zeros(R) for h in Hs}
    Jrow = {e: np.zeros(R) for e in etas}
    for k in range(1, int(Om.max()) + 1):
        idx = np.nonzero(sf & (Om == k))[0]
        if not len(idx):
            continue
        ell = L - ln[idx]
        mu_n = (-1) ** k
        for sg, ld in subsets(lg[idx, :k]):
            t = L / 2 - ld
            for h, H in Hs.items():
                c1, c2 = chi(t / H), chi((ell - t) / H)
                Rrow[h][idx] += sg * (t - ell) * (1 - c1 - c2)
                Orow[h][idx] += sg * c1 * (t - ell)
                Yrow[h][idx] += mu_n * sg * t * c1
            for e in etas:
                Jrow[e][idx] += mu_n * sg * np.maximum((0.5 - e) * L - ld, 0.0)
    Grow = np.where(isprime, ln, 0.0)
    # exact identity check (real): G = Ord - Y + R, row by row
    h0 = "1"
    ident = float(np.abs(Grow - (Orow[h0] - Yrow[h0] + Rrow[h0]))[sf].max())
    out = dict(N=N, L=L, S=S, X=X, rows=int(R), sf_rows=int(sf.sum()), prime_rows=int(isprime.sum()),
               identity_maxerr=ident, worlds={})
    for name in w:
        ww, uu = w[name], u[name]
        d = dict(mass=float(ww.sum() / X), G=float((ww * Grow).sum() / (S * X)), H={}, J={})
        for h, H in Hs.items():
            d["H"][h] = dict(
                H=H, H_over_L=H / L, claim_shape=(H / L) ** 0.01,
                SHmid_abs_SNL=float((uu * np.abs(Rrow[h])).sum() / (S * N / L)),
                absR_logp_SX=float((ww * np.abs(Rrow[h])).sum() / (S * X)),
                signedR_logp_SX=float((ww * Rrow[h]).sum() / (S * X)),
                ordinary_SX=float((ww * Orow[h]).sum() / (S * X)),
                Y_SX=float((ww * Yrow[h]).sum() / (S * X)))
        for e in etas:
            J = float((ww * Jrow[e]).sum() / (S * X))
            d["J"][str(e)] = dict(J_SX=J, target=0.75, margin=0.75 - J,
                                  H=e * L, H1_err=d["G"] + J - 1.0)
        out["worlds"][name] = d
    return out


def targets(args):
    return [int(eval(a, {"__builtins__": {}})) for a in args]


if __name__ == "__main__":
    Ns = targets(sys.argv[1:])
    spf = spf_sieve(max(Ns))
    with open(os.path.join(HERE, "audit.jsonl"), "a") as f:
        for N in Ns:
            r = dict(kind="x18", **run(N, spf))
            f.write(json.dumps(r) + "\n")
            print(json.dumps(r))
