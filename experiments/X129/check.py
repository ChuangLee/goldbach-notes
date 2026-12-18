"""Run from repo root: python3 -B experiments/X129/check.py
All spectra below are checked by integer arithmetic. No random sampling.
"""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import gcd, isqrt
import json


def prime(n):
    return n >= 2 and all(n % k for k in range(2, isqrt(n) + 1))


def pairs(S, n):
    return [(x, n-x) for x in S if n-x in S]


def distances(S):
    # Includes the zero difference with multiplicity |S|.
    return tuple(sorted(Counter(x-y for x in S for y in S).items()))


units = tuple(x for x in range(1, 24) if gcd(x, 24) == 1)
primes = tuple(x for x in units if prime(x))


def chi(bits, x):
    assert gcd(x, 24) == 1
    a, b, c = bits
    return (-1)**(a*((x-1)//2) + b*((x*x-1)//8) + c*(x % 3 == 2))


characters = {}
for bits in product((0, 1), repeat=3):
    assert all(chi(bits, x*y) == chi(bits, x)*chi(bits, y) for x in units for y in units)
    conductor = next(q for q in range(1, 25) if 24 % q == 0 and all(
        (x-y) % q or chi(bits, x) == chi(bits, y) for x in units for y in units))
    key = (conductor, chi(bits, 23))
    assert key not in characters  # Specific to 24. This is not true in general.
    characters[key] = bits
assert len({tuple(chi(c, x) for x in units) for c in characters.values()}) == len(units)


def read(S):
    assert set(S) <= set(primes)
    energy = {k: sum(chi(c, x) for x in S)**2 for k, c in sorted(characters.items())}
    even = sum(e for (_, sign), e in energy.items() if sign == 1)
    odd = sum(energy.values())-even
    assert even+odd == len(units)*len(S)
    assert even-odd == len(units)*len(pairs(S, 24))
    return dict(points=S, distances=distances(S), ordered_pairs=pairs(S, 24),
                q_sign_energy=[(q, s, e) for (q, s), e in energy.items()],
                even=even, odd=odd)


def coarsen(r):
    pts = r["points"]
    return (pts[:1], pts[-1:], r["distances"],
            tuple(sorted((q, e) for q, _, e in r["q_sign_energy"])))


def all24():
    groups = defaultdict(list)
    for size in range(len(primes)+1):
        for S in combinations(primes, size):
            r = read(S)
            groups[coarsen(r)].append(r)
    mixed = [g for g in groups.values() if len({len(r["ordered_pairs"]) for r in g}) > 1]
    A, B = read((5, 11, 13)), read((5, 7, 13))
    assert coarsen(A) == coarsen(B)
    assert (A["even"], A["odd"], B["even"], B["odd"]) == (20, 4, 12, 12)
    assert set(map(tuple, A["q_sign_energy"]))-set(map(tuple, B["q_sign_energy"])) == {
        (8, -1, 1), (8, 1, 9)}
    return dict(full=read(primes), example=[A, B], subsets=2**len(primes),
                signatures=len(groups), ambiguous_counts=len(mixed),
                ambiguous_positive=sum({bool(r["ordered_pairs"]) for r in g} == {True, False}
                                       for g in mixed),
                cases=[[(r["points"], len(r["ordered_pairs"])) for r in g] for g in mixed])


def controls():
    # Exactly flat nonzero Fourier intensities, certified by cyclic differences.
    flat = []
    for S in ((1, 2, 4), (1, 2, 6)):
        diff = Counter((x-y) % 7 for x in S for y in S)
        assert [diff[i] for i in range(7)] == [3]+[1]*6
        flat.append(dict(points=S, cyclic_differences=sorted(diff.items()),
                         six=[(x, y) for x in S for y in S if (x+y) % 7 == 6]))
    assert [len(r["six"]) for r in flat] == [2, 0]
    # Bloom's two noncongruent six-point patterns on prime addresses.
    seeds = ((0, 1, 4, 10, 12, 17), (0, 1, 8, 11, 13, 17))
    A, B = [tuple(2579+30*i for i in seed) for seed in seeds]
    N = 5278
    assert all(prime(x) and x < N and gcd(x, N) == 1 for x in A+B)
    assert distances(A) == distances(B) and (A[0], A[-1]) == (B[0], B[-1])
    assert tuple(A[0]+A[-1]-x for x in reversed(A)) != B
    assert [len(pairs(S, N)) for S in (A, B)] == [2, 0]
    return dict(flat7=flat, bloom=dict(N=N, A=A, B=B, distances=distances(A),
                pairs_A=pairs(A, N), pairs_B=pairs(B, N)))


if __name__ == "__main__":
    print(json.dumps({"N24": all24(), **controls()}, separators=(",", ":")))
