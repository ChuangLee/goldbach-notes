"""Finite Laurent polynomials over F2, represented by the occupied lattice sites."""
from collections import Counter, defaultdict
from itertools import product
import json

O = {(0, 0)}
p, q, r = O | {(1, 0)}, O | {(0, 1)}, {(1, 0), (0, 1)}
f, g = O | r, O | {(-1, 0), (0, -1)}


def shift(a, u, v):
    return {(x + u, y + v) for x, y in a}


def dilate(a, d):
    return {(x*d, y*d) for x, y in a}


def mul(a, b):
    if len(a) < len(b):
        a, b = b, a
    z = set()
    for i, j in b:
        z ^= shift(a, i, j)
    return z


def power(a, n):
    z = O
    while n:
        if n & 1:
            z = mul(z, a)
        a = dilate(a, 2)
        n //= 2
    return z


rules = (mul(p, q), mul(p, r), mul(q, r))
T = mul(rules[0], r)


def columns(Q):
    H = [mul(b, Q) for b in (r, q, p)]
    A = mul(Q, T)
    assert all(mul(j, h) == A for j, h in zip(rules, H))
    assert not (H[0] ^ H[1] ^ H[2])
    return A, H


def spaced(A, d):
    cells = {}
    for i, j in A:
        for x, y in product(range(i//d-1, i//d+2), range(j//d-1, j//d+2)):
            if (x, y) in cells:
                a, b = cells[x, y]
                assert max(abs(i-a), abs(j-b)) >= d
        cells[i//d, j//d] = i, j


def eight(d, L):
    Q = mul({(i, j) for i in range(L) for j in range(d)}, {(i, d-1-i) for i in range(d)})
    A, H = columns(Q)
    spaced(A, d)
    assert A == mul(mul(dilate(p, L), dilate(q, d)), dilate(r, d))
    assert len(A) == 8 and list(map(len, H)) == [2*L*d, 2*L*d, 2*d*d]
    assert len(H[0] & H[1]) == 2*L*d-d*d
    return dict(D=d, L=L, A=sorted(A), weights=list(map(len, H)), pair=len(H[0] & H[1]))


def stripes(d, k):
    Q = set()
    for i in range(3*k*k):
        a, b = [(1, 0), (0, 1), (1, 1)][i//k % 3]
        for j in range(k):
            if (a*i+b*j) % 2:
                Q.add((i, j))
    A, H = columns(Q)
    A = dilate(A, d)
    spaced(A, d)
    tile = [{(i, 0) for i in range(d)}, {(0, i) for i in range(d)},
            {(i, d-1-i) for i in range(d)}]
    H = [mul(dilate(h, d), mul(tile[i], tile[j]))
         for h, (i, j) in zip(H, ((0, 1), (0, 2), (1, 2)))]
    assert all(mul(j, h) == A for j, h in zip(rules, H))
    assert not set.intersection(*H)
    B = [shift(h, t*k*d, 0) for h, t in zip(H, (0, -1, 1))]
    return dict(D=d, K=k, endpoints=len(A), weights=list(map(len, H)),
                after_shift=len(set.intersection(*B)))


def spread(Q, t, R, d):
    """Tilted coordinates u=i-j, v=2i-j. Push u sides first, v sides last."""
    def tilted(i, j):
        return i-j, 2*i-j

    def lattice(u, v):
        return v-u, v-2*u

    assert d & (d-1) == 0
    stencil = {tilted(*z) for z in t}
    A = {tilted(*z) for z in mul(Q, t)}
    bands = [(min(z[k] for z in stencil), max(z[k] for z in stencil)) for k in (0, 1)]
    groups = defaultdict(set)
    for z in A:
        for k, (lo, hi) in enumerate(bands):
            if z[k] < hi or z[k] >= R+lo:
                sign = -1 if z[k] < hi else 1
                groups[k, sign, z[k], z[1-k] % d].add(z[1-k])
                break
        else:
            raise AssertionError('not a zero-energy interior')
    out, C = set(), set()
    for k in (0, 1):
        for sign in (-1, 1):
            def ordered(u, v):
                return (u, v) if k == 0 else (v, u)

            options = {(sign*i, j) for i, j in (ordered(*z) for z in stencil)}
            a, b = min(options)
            assert sum(i == a for i, j in options) == 1
            rest = options - {(a, b)}
            gap = (2+k)*d
            target = max([R-1 if sign == 1 else 0] + [sign*z[k] for z in out]) + gap
            for key, sites in sorted(groups.items()):
                if key[:2] != (k, sign):
                    continue
                start = key[2]*sign
                rows = defaultdict(set)
                rows[start] = sites
                for n in range(start, target, d):
                    row = rows.pop(n, set())
                    if not row:
                        continue
                    C ^= {ordered(sign*(n-a*d), j-b*d) for j in row}
                    for i, j in rest:
                        rows[n+(i-a)*d] ^= {s+(j-b)*d for s in row}
                for n, row in rows.items():
                    out ^= {ordered(sign*n, s) for s in row}
                target += (bands[k][1]-bands[k][0])*d+gap
    C = {lattice(*z) for z in C}
    A = {lattice(*z) for z in out}
    Q1 = Q ^ mul(C, power(t, d-1))
    assert mul(Q1, t) == A
    spaced(A, d)
    return Q1, A


def patch(kind, d, R):
    mask = {(v-u, v-2*u) for u, v in product(range(R), repeat=2)}
    if kind == 'triple':
        Q = {(i, j) for i, j in mask if i*j % 2}
        Q, A = spread(Q, T, R, d)
        checked, H = columns(Q)
        assert A == checked
        assert not set.intersection(*H)
        bins = [Counter((i//2, j//2) for i, j in h) for h in H]
        lower = sum(min(z[k] for z in bins) for k in bins[0])
    else:
        Q = {(i, j) for i, j in mask if (i-j) % 6 in (2, 4)}
        Q, A = spread(Q, mul(f, g), R, d)
        H = [mul(g, Q), mul(f, Q)]
        assert mul(f, H[0]) == mul(g, H[1]) == A
        lower = len(H[0] & H[1])
    return dict(case=kind, D=d, R=R, endpoints=len(A), weights=list(map(len, H)),
                matched_lower=lower)


def split(k):
    d = 2**k
    F = power(f, d-1)
    assert F == {(i, j) for i, j in product(range(d), repeat=2) if i & j == 0}
    H, K = mul(F, dilate(g, d)), mul(power(g, d-1), dilate(f, d))
    A = dilate(mul(f, g), d)
    assert mul(f, H) == mul(g, K) == A
    assert len(H & K) == 4*d-3
    return dict(k=k, D=d, weights=[len(H), len(K)], common=len(H & K))


def carry(k):
    d = 2**k
    F = power(f, d-1)
    actual = Counter(((i+a) % d, (j+b) % d) for i, j in F for a, b in F)
    frontier = {(1, 1, 1)}
    for _ in range(k):
        frontier = {w for a, b, c in frontier for w in
                    ((2*b, 2*c, a+b+c), (2*c, 2*c, 2*c))}
    peak = max(c for a, b, c in frontier)
    assert max(actual.values()) == peak
    return [k, peak]


if __name__ == '__main__':
    data = dict(eight=[eight(d, L) for d, L in [(3, 10), (7, 173), (16, 512)]],
                stripes=[stripes(d, k) for d, k in [(3, 4), (5, 8), (2, 20)]],
                split=[split(k) for k in range(1, 10)],
                mod_max=[carry(k) for k in range(1, 8)],
                repaired=[patch(t, d, R) for t in ('triple', 'triangle')
                          for d, R in [(2, 96), (2, 384), (4, 192)]])
    print(json.dumps(data, indent=2))
