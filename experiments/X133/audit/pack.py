"""Exact finite tests for X133.  Run from project root, no dependencies."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb, exp, floor, prod
import json


def sizes(k, t):
    mean = k-(k-1)*t
    lo = floor(mean)
    return {s: w for s, w in [(lo, 1-(mean-lo)), (lo+1, mean-lo)] if w}


def price(k, t):
    return sum(k*w/s for s, w in sizes(k, t).items())


def palette(k, q, t):
    # A size-biased uniform random subset with two successive hit sizes.
    weights = sizes(k, t)
    mass = {}
    for mask in range(1, 1 << k):
        s = mask.bit_count()
        if s in weights:
            mass[mask] = k*q*weights[s]/(s*comb(k, s))
    r = sum(mass.values())
    assert r == q*price(k, t) < 1
    mass[0] = 1-r
    f0 = (1-(r-q)/t)/(1-r)
    assert 0 <= f0 <= 1/t
    for i in range(k):
        tilt = {a: w*(0 if a >> i & 1 else 1/t if a else f0) for a, w in mass.items()}
        assert sum(tilt.values()) == 1
        for j in range(k):
            assert sum(w for a, w in tilt.items() if a >> j & 1) == (0 if i == j else q)
    return mass, f0


def verify(k, t, children, q=None):
    """Enumerate the actual joint law first, then test all transversal moments."""
    n = len(children)
    star = q is None
    d = len(children[0]) + (not star)
    if star:
        q = t**d
    p = q if star else q*t**(d-1)
    latent, f0 = palette(k, q, t)
    full = (1 << k)-1
    laws = [latent]*n
    if star:
        laws[0] = {full: F(1)}
    atoms = defaultdict(F)
    for latent_set in product(*laws):
        old = prod(laws[i][a] for i, a in enumerate(latent_set))
        updates = []
        for v, ch in enumerate(children):
            avail = latent_set[v]
            cut = p if star and not v else p/q
            for w in ch:
                avail &= ~latent_set[w]
                cut *= 1/t if latent_set[w] else f0
            assert 0 <= cut <= 1
            cases = [(0, 1-cut), (avail, cut)] if avail else [(0, F(1))]
            updates.append([(a, w) for a, w in cases if w])
        for draw in product(*updates):
            atoms[tuple(a for a, _ in draw)] += old*prod(w for _, w in draw)
    assert sum(atoms.values()) == 1 and min(atoms.values()) > 0
    hits = defaultdict(F)
    for sets, mass in atoms.items():
        assert all(not sets[v] & sets[w] for v, row in enumerate(children) for w in row)
        for test in product(*[[-1]+[i for i in range(k) if a >> i & 1] for a in sets]):
            hits[test] += mass
    forbidden = 0
    for test in product(range(-1, k), repeat=n):
        conflict = any(test[v] != -1 and test[v] == test[w]
                       for v, row in enumerate(children) for w in row)
        forbidden += conflict
        assert hits[test] == (0 if conflict else p**(n-test.count(-1)))
    cost = [sum(w for sets, w in atoms.items() if sets[v])/p for v in range(n)]
    if star:
        assert all(r == price(k, t) for r in cost[1:])
        assert sum(w for sets, w in atoms.items() if sets[0] == full) == p*(1-(price(k,t)-1)*p/t)**d
    else:
        assert max(cost) <= price(k,t)*(1+q/t)**(d-1)
    return dict(graph="star" if star else "tree", k=k, d=d, t=t, q=q, p=p, children=children,
                hit_sizes=sizes(k,t), price_by_vertex=cost, atoms=len(atoms),
                all_tests=len(hits), forbidden=forbidden, max_error=0)


def negative(k, d, p, centers):
    # Event on all leaves, singleton of color 0, with all center cells empty.
    need = 1-(1-(k-1)*p)**centers
    atom = (p/k)**d-p**d*need
    return dict(k=k, leaves=d, centers=centers, p=p, forced_atom=atom,
                conditional_any_center=need*k**d)


def envelope(k, d, u):
    t0 = exp(-u/d)
    t = exp(-(u-u**0.5)/d)
    e = exp(-u**0.5)
    assert t*(1+e) <= 1 and (k-1)*t*e < 1
    return dict(k=k, d=d, log_inverse_p=u, star=round(price(k,t0),9),
                tree_upper=round(price(k,t)*(1+e)**(d-1),9))


def binary_tree(d, q, test_a):
    """Compare direct alternating inclusion-exclusion with the two-step recursion."""
    b = d-1
    t = b*b*q/(1+(b*b-1)*q)
    assert 0 < t <= 1-q
    p = q*t**b
    optimum = 1-(1-t)*(1-q)**b
    sample = verify(2, t, [list(range(1, b+1))]+[[]]*b, q)
    assert sample['price_by_vertex'][0] == 1+optimum
    # Odd root, b even children, b^2 odd grandchildren, b^3 even leaves.
    # Only the even levels are fixed. Every touched even vertex counts once.
    rows = []
    for a in [optimum, test_a]:
        total = F(0)
        for root, *grand in product([0,1], repeat=1+b*b):
            covered = b*sum(grand) + sum(root or any(grand[z*b:(z+1)*b])
                                         for z in range(b))
            total += (-p)**(root+sum(grand))/a**covered
        prod_q = (1-p/a**b)**b
        by_recursion = (1+(prod_q-1)/a)**b-p*(prod_q/a)**b
        assert total == by_recursion
        rows.append(dict(a=a, conditional_empty=total))
    assert rows[0]['conditional_empty'] > 0 and rows[1]['conditional_empty'] < 0
    return dict(d=d, p=p, q=q, t=t, price=1+optimum, tests=sample['all_tests'],
                inclusion_exclusion=rows)


def main():
    report = dict(
        binary=[binary_tree(2, F(1,4), F(1,4)), binary_tree(3, F(1,9), F(3,10))],
        exact=[verify(4, F(1, 3), [[1,2,3],[],[],[]]),
               verify(4, F(1, 2), [[1,2,3],[],[],[]]),
               verify(3, F(1, 2), [[1,2],[3,4],[],[],[]], F(1,16))],
        forced=[negative(3, 3, F(1,54), 1), negative(3, 3, F(1,54), 2),
                negative(4, 3, F(1,27), 1)],
        bounds=[envelope(20,d,400) for d in (4,100,400,2000,8000,40000)])
    assert [row["forced_atom"] < 0 for row in report["forced"]] == [False, True, True]
    print(json.dumps(report, ensure_ascii=False, indent=2, default=str))


if __name__ == "__main__":
    main()
