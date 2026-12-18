"""X132: classify a prescribed weak order of the valley bottoms. Rational arithmetic."""
import json
import random
import sys
from itertools import pairwise, product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "far"))
from replay import Q, atom, band, total, encode


def partitions(m):
    """Every permutahedron face, as an ordered partition of the row indices."""
    if not m:
        yield ()
        return
    for p in partitions(m - 1):
        for j in range(len(p)):
            yield p[:j] + (p[j] + (m - 1,),) + p[j + 1:]
        for j in range(len(p) + 1):
            yield p[:j] + ((m - 1,),) + p[j:]


def contained_mass(rho, a, b):
    return sum((max(0, min(b, y) - max(a, x)) * s
                for x, y, s in rho.pieces() if x < y), Q()) + sum(
                    v for z, v in rho.a.items() if a <= z <= b)


def greatest(d, w, rho, r, groups):
    """Choose one group's largest feasible height at a time, highest group first."""
    assert sum(w) == rho.mass()
    n = len(d)
    fixed = {}
    skyline = sorted(set(rho.knots() + list(d)))
    for group in reversed(groups):
        lo = max(Q(), max(d[i] - w[i] / r for i in range(n) if i not in fixed))
        hi = min([d[i] for i in group] + list(fixed.values()))
        if lo > hi:
            return None
        suffix = set(fixed) | set(group)
        checks = [(b, {i for i in suffix if d[i] <= b})
                  for b in sorted({d[i] for i in suffix})]
        levels = sorted(set(skyline) | set(fixed.values()) | {lo, hi})

        def scores(a):
            # All unfinished lower rows have effective bottom a on [a,b].
            return [contained_mass(rho, a, b) - sum(w[i] for i in K)
                    - r * sum(max(0, min(d[i], b) - fixed.get(i, a))
                              for i in range(n) if i not in K) for b, K in checks]

        def mandatory(a):
            for z in [a] + [v for v in levels if v > a]:
                active = sum(fixed.get(i, a) <= z < d[i] for i in range(n))
                if r * active > rho.level(z):
                    return False
            return True

        # On an open cell every score is affine. At either endpoint test
        # the closed interval, including a possible atom at the new bottom.
        cuts = sorted((v for v in levels if lo <= v <= hi), reverse=True)
        chosen = None
        for j, b in enumerate(cuts):
            if mandatory(b) and min(scores(b)) >= 0:
                chosen = b
                break
            if j + 1 == len(cuts):
                break
            a = cuts[j + 1]
            x = (2 * a + b) / 3
            if not mandatory(x):
                continue
            y = (a + 2 * b) / 3
            roots = {x - s * (y - x) / (t - s)
                     for s, t in zip(scores(x), scores(y)) if t != s}
            for z in sorted(roots, reverse=True):
                if a < z < b and min(scores(z)) >= 0:
                    chosen = z
                    break
            if chosen is not None:
                break
        if chosen is None:
            return None
        fixed.update(dict.fromkeys(group, chosen))
    return tuple(fixed[i] for i in range(n))


def feasible(d, w, rho, r, u):
    """Independent exhaustive Hall test with no use of the group order."""
    n = len(d)
    if any(a > b for a, b in zip(u, d)):
        return False
    need = [v - r * (b - a) for a, b, v in zip(u, d, w)]
    if min(need) < 0:
        return False
    events = sorted(set(rho.knots() + list(d) + list(u)))
    cells = []
    for x, y in pairwise(events):
        receivers = sum(1 << i for i in range(n) if u[i] <= x < d[i])
        mass = (rho.level(x) - r * receivers.bit_count()) * (y - x)
        if mass < 0:
            return False
        cells.append((receivers, mass))
    for z, v in rho.a.items():
        cells.append((sum(1 << i for i in range(n) if u[i] <= z <= d[i]), v))
    for K in range(1, 1 << n):
        if sum(need[i] for i in range(n) if K >> i & 1) > sum(
                q for M, q in cells if M & K):
            return False
    return True


def boundary(face):
    """Split one nontrivial block, with either order of the two new blocks."""
    for i, block in enumerate(face):
        for mask in range(1, (1 << len(block)) - 1):
            left = tuple(v for k, v in enumerate(block) if mask >> k & 1)
            right = tuple(v for k, v in enumerate(block) if not (mask >> k & 1))
            yield face[:i] + (left, right) + face[i+1:]


def model(peaks, masses, rho, speed):
    d, w, r = tuple(map(Q, peaks)), tuple(map(Q, masses)), Q(2, speed)
    m = len(d)
    by_dim = [[] for _ in range(m)]
    bottoms = {}
    for p in partitions(m):
        u = greatest(d, w, rho, r, p)
        if u is not None:
            assert feasible(d, w, rho, r, u)
            by_dim[m - len(p)].append(p)
            bottoms[p] = u
    rank = [0]
    for k in range(1, m):
        ind = {q: i for i, q in enumerate(by_dim[k - 1])}
        pivots = {}
        for p in by_dim[k]:
            col = sum(1 << ind[q] for q in boundary(p))
            while col:
                j = col.bit_length()
                if j not in pivots:
                    pivots[j] = col
                    break
                col ^= pivots[j]
        rank.append(len(pivots))
    rank.append(0)
    return dict(S=speed, faces=list(map(len, by_dim)),
                betti_mod2=[len(F) - rank[k] - rank[k+1] for k, F in enumerate(by_dim)],
                greatest_in_first_order=bottoms.get(tuple((i,) for i in range(m))))


def random_checks():
    rng = random.Random(132160)
    count = 0
    d = tuple(map(Q, (2, 3, 4)))
    for _ in range(12):
        rows = []
        for b in d:
            lo = Q(rng.randrange(int(b)))
            rows.append(band(lo, b, rng.choice([1, 2])) +
                        atom(rng.randint(int(lo), int(b)), rng.randint(1, 3)))
        rho = total(rows)
        w = tuple(row.mass() for row in rows)
        grid = list(product(*[range(int(2*b)+1) for b in d]))
        good = []
        for p in grid:
            u = tuple(Q(t, 2) for t in p)
            if feasible(d, w, rho, Q(1), u):
                good.append(u)
        for block in partitions(len(d)):
            u = greatest(d, w, rho, Q(1), block)
            if u is not None:
                assert feasible(d, w, rho, Q(1), u)
            for t in good:
                ordered = [t[i] for group in block for i in group]
                if (ordered == sorted(ordered) and
                        all(len({t[i] for i in group}) == 1 for group in block)):
                    assert u is not None and all(x <= y for x, y in zip(t, u))
            count += 1
    return count


def main():
    two = [model([3, 4], [2, 3], band(1, 4) + band(2, 3, 2), s)
           for s in [2, 4]]
    assert [a["betti_mod2"] for a in two] == [[2, 0], [1, 0]]
    examples = []
    for m, k, speed in [(3, 2, 2), (3, 2, 3), (4, 2, 2), (4, 3, 2), (5, 2, 2)]:
        W = k + 2 + sum(range(1, m+1))
        d = list(range(4, m+4))
        w = [W+i for i in range(1, m+1)]
        rho = band(1, 2, k) + band(2, 3, m*W-k) + total([band(3, z) for z in d])
        examples.append(dict(m=m, k=k, **model(d, w, rho, speed)))
    assert [a["betti_mod2"] for a in examples] == [
        [1, 1, 0], [1, 0, 0], [1, 3, 0, 0], [1, 0, 1, 0], [1, 6, 0, 0, 0]]
    print(json.dumps(dict(two=two, skeleton=examples, checked_orders=random_checks()),
                     default=encode))


if __name__ == "__main__":
    main()
