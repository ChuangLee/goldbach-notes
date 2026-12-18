"""Exact finite tests for WITNESS. No dependencies. Emits witness.json on stdout."""
import json
from fractions import Fraction as Q
from math import isqrt, prod


def max_linear(a, b, cost):
    """Primal dictionary simplex, Bland pivots. Max c.x for Ax <= b, x >= 0, b >= 0."""
    rows = [list(map(Q, row + [rhs])) for row, rhs in zip(a, b)]
    result = list(map(Q, cost)) + [Q(0)]
    cols = list(range(len(cost)))
    basis = list(range(len(cols), len(cols) + len(rows)))
    steps = 0
    while True:
        candidates = [s for s in range(len(cols)) if result[s] > 0]
        if not candidates:
            break
        s = min(candidates, key=cols.__getitem__)
        _, _, r = min((row[-1] / row[s], basis[i], i)
                      for i, row in enumerate(rows) if row[s] > 0)
        w = rows[r][s]
        rows[r][s] = Q(1)
        row = rows[r] = [v / w for v in rows[r]]
        active = [j for j, v in enumerate(row) if v]
        # The objective constant is stored with opposite sign.
        for other in rows + [result]:
            mult = other[s]
            if not mult or other is row:
                continue
            other[s] = Q(0)
            for j in active:
                other[j] -= mult * row[j]
        cols[s], basis[r] = basis[r], cols[s]
        steps += 1
        assert steps < 10000 and all(line[-1] >= 0 for line in rows)
    primal = [Q(0)] * len(cost)
    dual = [Q(0)] * len(rows)
    for i, k in enumerate(basis):
        if k < len(cost):
            primal[k] = rows[i][-1]
    for j, k in enumerate(cols):
        if k >= len(cost):
            dual[k-len(cost)] = -result[j]
    return -result[-1], primal, dual, steps


def finite_tables(n, tests):
    order = [x for x in range(1, 1 << n)]
    a, b = [], []
    m = len(tests)
    for s in order:
        phi = [int((s & t) == t) for t in tests]
        neg = [-u for u in phi]
        a.extend([[1] + neg + phi, [0] + phi + neg])
        b.extend([0, 1])
    val, primal, dual, steps = max_linear(a, b, [1] + [0]*(2*m))
    coeff = [primal[1+i]-primal[1+m+i] for i in range(m)]
    plus = [Q(0)] + dual[0::2]
    minus = [1-val] + dual[1::2]
    # Check both certificates directly on every input, independent of the pivot sequence.
    assert sum(plus) == sum(minus) == 1 and min(plus+minus) >= 0
    assert val == primal[0] and 0 < val < 1 and plus[0] == 0
    for s in order:
        assert val <= sum(w for w, t in zip(coeff, tests) if s&t == t) <= 1
    for t in tests:
        assert all(t - (1 << j) in tests or t == 1 << j for j in range(n) if t & (1 << j))
        assert not sum(plus[s]-minus[s] for s in order if s&t == t)
    return plus, minus, dict(alpha=str(val), eligible=tests, pivots=steps,
                             weight={str(t): str(w) for t, w in zip(tests, coeff) if w})


def sieve(n):
    p = bytearray(b'\1')*(n+1)
    p[:2] = bytes(2)
    for j in range(2, isqrt(n)+1):
        if p[j]:
            p[j*j::j] = bytes(1+(n-j*j)//j)
    return p


def centers(base, primes, start):
    r = base[0]
    h = [p-r for p in base[1:]]
    radius = max(h)
    assert all(primes[p] for p in base)
    zeros = [j for j in range(-radius, radius+1, 2) if j not in h and j]
    patterns = {}
    for q in range(start | 1, len(primes)-radius, 2):
        if not primes[q] or any(primes[q+i] for i in zeros):
            continue
        s = sum(primes[q+i] << j for j, i in enumerate(h))
        patterns.setdefault(s, q)
        if len(patterns) == 1 << len(h):
            break
    assert len(patterns) == 1 << len(h), (r, len(patterns))
    out = []
    for s in range(len(patterns)):
        q = patterns[s]
        actual = [i for i in range(-radius, radius+1) if primes[q+i]]
        assert actual == [0] + [i for j, i in enumerate(h) if s & (1 << j)]
        out.append(q)
    return dict(base=base, shifts=h, radius=radius, prime_by_mask=out, start=start)


def joint(mass, test):
    law = {}
    for i, v in enumerate(mass):
        law[i & test] = law.get(i & test, Q(0)) + v
    return law


def experiment(n, tests):
    a, b, certificate = finite_tables(n, tests)
    assert all(joint(a, t) == joint(b, t) for t in tests)
    first = min((t for t in range(1 << n) if joint(a, t) != joint(b, t)),
                key=lambda t: (t.bit_count(), t))
    # Control: keep both probability lists and the very same primes, permute the physical bits.
    # Choose the first permutation that changes an eligible answer.
    mismatch = 0
    for k in range(1, n):
        def rotate(s):
            return ((s << k) | (s >> (n-k))) & ((1 << n)-1)
        shifted = [b[rotate(s)] for s in range(1 << n)]
        mismatch = sum(joint(a, t) != joint(shifted, t) for t in tests)
        if mismatch:
            break
    certificate.update(plus=list(map(str, a)), minus=list(map(str, b)),
                       first_distinct=dict(mask=first, plus=str(joint(a, first)[first]),
                                           minus=str(joint(b, first)[first])),
                       shifted_control=dict(rotated=k, mismatched=mismatch))
    return certificate


def inversion():
    # A finite prefix of (6), several independent activations and one forbidden extension.
    d = [Q(1, 2**(j+4)) for j in range(7)]
    a = [0] + [s for s in range(1, 1 << len(d))
               if s.bit_count() <= (s & -s).bit_length()]
    products = {s: prod([q for j, q in enumerate(d) if s >> j & 1], start=Q(1)) for s in a}
    mass = {s: sum((-1)**((u ^ s).bit_count()) * w
                   for u, w in products.items() if u & s == s) for s in a}
    assert min(mass.values()) > 0 and sum(mass.values()) == 1
    assert all(sum(w for u, w in mass.items() if u & s == s) == v for s, v in products.items())
    assert all(u & 3 != 3 for u in mass)
    return dict(block_probabilities=list(map(str, d)), legal=len(a), mass={s: str(w) for s, w in mass.items()},
                excluded_pair_independent=str(d[0]*d[1]), excluded_pair_joint="0")


def full():
    primes = sieve(2_000_000)
    base = [11, 13, 17, 19, 23, 29, 31]
    cat1 = centers(base, primes, 103)
    cat2 = centers(base, primes, 850001)
    assert max(cat1['prime_by_mask']) < min(cat2['prime_by_mask'])
    # Change the root and the positions together on a separately chosen five-bit test.
    cat3 = centers([13, 17, 19, 23, 29, 31], primes, 103)
    result = {}
    for typ, n, k in [('smallest', 6, 0), ('larger', 6, 1), ('transfer', 5, 0)]:
        tests = [t for t in range(1, 1 << n) if t.bit_count() <= (t & -t).bit_length()+k]
        r = experiment(n, tests)
        # Reconstruct the observed pattern *from primes*, including every coordinate
        # on both sides of the root. All non-variable sites have fixed answers.
        catalogs = [cat3] if typ == 'transfer' else [cat1, cat2]
        r['replayed'] = []
        for cat in catalogs:
            raw = [sum(primes[q+h] << i for i, h in enumerate(cat['shifts']))
                   for q in cat['prime_by_mask']]
            aa = [Q(r['plus'][s]) for s in raw]
            bb = [Q(r['minus'][s]) for s in raw]
            assert all(joint(aa, t) == joint(bb, t) for t in tests)
            assert sum(v for s, v in zip(raw, aa) if s) == 1
            assert sum(v for s, v in zip(raw, bb) if s) == Q(r["alpha"])
            r['replayed'].append(dict(root=cat['base'][0], start=cat['start'], tested=len(tests)))
        result[typ] = r
    return dict(catalogs=[cat1, cat2, cat3], certificates=result, activation=inversion())


if __name__ == "__main__":
    print(json.dumps(full(), indent=2))
