"""L10-E: which square minors of the DFT matrix of Z/M vanish?  (h^0 = h^1 > 0 for the pair (k^A, F k^B))
Run: python3 -B experiments/L10-edge-cocycle/vanishing.py
Floating point with threshold 1e-9 on |det|; minors of size k have |det| <= k^{k/2}, nonzero ones are
algebraic integers of bounded degree, so tiny nonzero values are not expected at these sizes, but this is
numerical evidence, not a proof.
"""
import itertools, numpy as np
def is_interval(S, M):
    S = sorted(S); k = len(S)
    return any(all(((s + j) % M) in S for j in range(k)) for s in S)
def is_ap(S, M):   # arithmetic progression mod M with step coprime to M
    S = set(S); k = len(S)
    from math import gcd
    for d in range(1, M):
        if gcd(d, M) != 1: continue
        for s in S:
            if all(((s + j * d) % M) in S for j in range(k)): return True
    return False
for M in range(2, 11):
    F = np.exp(-2j * np.pi * np.outer(np.arange(M), np.arange(M)) / M)
    tot = zero = zero_ap = 0
    for k in range(1, M):
        subs = list(itertools.combinations(range(M), k))
        ap = [is_ap(S, M) for S in subs]
        for i, A in enumerate(subs):
            sub = F[np.array(A)][:, [list(B) for B in subs]]          # (k, nsubs, k)
            dets = np.abs(np.linalg.det(np.transpose(sub, (1, 0, 2))))
            z = dets < 1e-9
            tot += len(subs); zero += int(z.sum())
            if ap[i]: zero_ap += int(z.sum())
            else: zero_ap += int(sum(1 for j in np.nonzero(z)[0] if ap[j]))
    print(f"M={M:2d}  square minors {tot:7d}  vanishing {zero:6d}  vanishing with one side an AP (coprime step) {zero_ap}")
