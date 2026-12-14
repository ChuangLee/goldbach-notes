"""R19 [A]. Numerical audit of B's X19 even-layer readings (EVcenter, EVtail, e_k, EVratio, EVtwo,
EVhigh, EVbias at k=6) on real primes and the two fake sources of audit_x18.py, plus the finite-N
ordinary-integer reference (all n in N-I, normalised by X).
Run: tools/run-limited.sh -m 3 python3 x/rev/gen/R19/audit_x19.py N [N ...]"""
import json, math, os, sys
import numpy as np
from audit_x18 import spf_sieve, singular, factor_rows, subsets, source, targets, HERE

C = {2: 0.6931471806, 4: -0.2386387350, "ge6": 0.0454915544}


def Brows(Om, sf, lg, ln):
    B = np.zeros(len(ln))
    for k in range(1, int(Om.max()) + 1):
        idx = np.nonzero(sf & (Om == k))[0]
        if len(idx):
            for sg, ld in subsets(lg[idx, :k]):
                B[idx] += sg * np.maximum(ln[idx] / 2 - ld, 0.0)
    return B


def layers(wt, B, Om, sf, norm, kmax=8):
    d = {}
    for k in range(2, kmax + 1, 2):
        m = sf & (Om == k)
        d[str(k)] = dict(e=float((wt * B)[m].sum() / norm),
                         P=float((wt * np.maximum(B, 0))[m].sum() / norm),
                         Q=float((wt * np.maximum(-B, 0))[m].sum() / norm),
                         rows=int((m & (wt > 0)).sum()))
    return d


def run(N, spf):
    L, S, X = math.log(N), singular(N, spf), N / 12.0
    p, n, Om, sf, lg = source(N, spf)
    lp, ln = np.log(p), np.log(n)
    B = Brows(Om, sf, lg, ln)
    lam = np.where(Om % 2 == 0, 1.0, -1.0)
    isprime = Om == 1
    odd3 = float(np.abs(B[sf & (Om % 2 == 1) & (Om >= 3)]).max(initial=0.0))
    w = {"real": lp, "del": lp * (~isprime) * (lp.sum() / lp[~isprime].sum()), "par": lp * (1 + lam)}
    # ordinary references: every integer n in N-I (B's literal (G), norm X), and the same restricted
    # to (n,N)=1 (norm X*phi(N)/N), which matches the support of the prime source.
    allr = np.arange(N - N // 3, N - N // 4, dtype=np.int64)
    ref, refc, cop = None, None, 0
    for c in np.array_split(allr, max(8, len(allr) // 400000)):
        o, s, g = factor_rows(c, spf)
        Bc = Brows(o, s, g, np.log(c))
        co = (np.gcd(c, N) == 1).astype(float)
        cop += co.sum()
        r, rc = layers(np.ones(len(c)), Bc, o, s, 1.0), layers(co, Bc, o, s, 1.0)
        if ref is None:
            ref, refc = r, rc
        else:
            for k in r:
                for q in r[k]:
                    ref[k][q] += r[k][q]
                    refc[k][q] += rc[k][q]
    for k in ref:
        for q in "ePQ":
            ref[k][q] /= X
            refc[k][q] /= cop
    out = dict(N=N, L=L, S=S, X=X, odd_ge3_maxabsB=odd3, ordinary=ref, ordinary_coprime=refc,
               limits=dict(c2=C[2], c4=C[4], c_ge6=C["ge6"], EVratio=9 * math.log(2) / 8,
                           EVtwo=math.log(2) + 0.125, EVhigh=C["ge6"] + 0.125, EVbias6=0.005), worlds={})
    even = sf & (Om % 2 == 0)
    for name, ww in w.items():
        lay = layers(ww, B, Om, sf, S * X)
        G = float((ww * ln)[isprime].sum() / (S * X))
        d = dict(G=G, EVcenter_A=float((ww * B)[sf].sum() / (S * X)), layers=lay,
                 even_sum=float((ww * B)[even].sum() / (S * X)),
                 high_sum=float((ww * B)[even & (Om >= 6)].sum() / (S * X)),
                 EVtail={str(K): float((ww * np.abs(B))[even & (Om >= K)].sum() / (S * X)) for K in (4, 6, 8)},
                 tail_claim_shape={str(K): 2 ** (-K / 100) for K in (4, 6, 8)})
        d["e2_minus_EVratio"] = lay["2"]["e"] - 9 * math.log(2) / 8
        d["high_minus_EVhigh"] = d["high_sum"] - (C["ge6"] + 0.125)
        for tag, rf in (("bias6", ref), ("bias6_coprime", refc)):
            r6, l6 = rf["6"], lay["6"]
            if r6["P"] > 0 and r6["Q"] > 0:
                a, b = l6["P"] / r6["P"], l6["Q"] / r6["Q"]
                d[tag] = dict(alpha=a, beta=b, h=min(r6["P"], r6["Q"]) * max(a - b, 0.0))
        d["alpha_beta"] = {k: [lay[k]["P"] / ref[k]["P"] if ref[k]["P"] else None,
                               lay[k]["Q"] / ref[k]["Q"] if ref[k]["Q"] else None] for k in lay}
        out["worlds"][name] = d
    return out


if __name__ == "__main__":
    Ns = targets(sys.argv[1:])
    spf = spf_sieve(max(Ns))
    with open(os.path.join(HERE, "audit.jsonl"), "a") as f:
        for N in Ns:
            r = dict(kind="x19", **run(N, spf))
            f.write(json.dumps(r) + "\n")
            print(json.dumps(r))
