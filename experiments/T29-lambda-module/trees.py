"""Finite exact checks for the tree criteria and the sharp support budget."""

from collections import Counter
from itertools import combinations
from math import comb
from random import Random


def tree_order(points, p, weight, level=0):
    """Return marginal energies with one realizing leaf for every prefix."""
    if len(points) <= 1:
        return [(0, point) for point in points]
    children = {}
    modulus = p ** (level + 1)
    for point in points:
        children.setdefault(point % modulus, []).append(point)
    marginals = sorted(
        entry
        for child in children.values()
        for entry in tree_order(child, p, weight, level + 1)
    )
    return [(cost + index * weight(level), point)
            for index, (cost, point) in enumerate(marginals)]


def level_cost(points, modulus):
    return sum(comb(n, 2) for n in Counter(x % modulus for x in points).values())


def tree_checks():
    totals = Counter()
    for p, width in [(2, 10), (3, 10), (5, 9)]:
        for size in range(1, 7):
            for points in combinations(range(width), size):
                depths = []
                modulus = p
                while modulus < width:
                    depths.append(modulus)
                    modulus *= p
                ordinary = tree_order(points, p, lambda h: int(h > 0))
                fibre = tree_order(points, p, lambda h: 1 if h == 0 else (p-1)*p**(h-1))
                for j in range(1, size + 1):
                    prefix = [point for _, point in ordinary[:j]]
                    costs = []
                    for subset in combinations(points, j):
                        costs.append(tuple(level_cost(subset, d) for d in depths))
                    marginal_sum = sum(c for c, _ in ordinary[:j])
                    assert marginal_sum == min(map(sum, costs))
                    assert sum(level_cost(prefix, d) for d in depths) == marginal_sum

                    separate = []
                    for modulus in depths:
                        capacities = Counter(x % modulus for x in points)
                        prices = sorted(v for c in capacities.values() for v in range(c))
                        separate.append(sum(prices[:j]))
                    feasible = tuple(separate) in costs
                    assert feasible == all(level_cost(prefix, d) == e
                                           for d, e in zip(depths, separate))

                    def valuation(row):
                        return comb(j, 2) + sum((d-d//p)*cost
                                               for d, cost in zip(depths, row))

                    assert sum(c for c, _ in fibre[:j]) == min(map(valuation, costs))
                    totals["prefix sizes"] += 1
                    totals["incompatible sizes"] += int(not feasible)
    return dict(totals)


def balanced(points, p, n):
    for h in range(1, n + 1):
        modulus = p ** h
        counts = Counter(x % modulus for x in points)
        if max(counts.get(c, 0) for c in range(modulus)) - min(
                counts.get(c, 0) for c in range(modulus)) > 1:
            return False
    return True


def balanced_rows(remaining, p, n, k):
    power = 1
    while power * p <= k:
        power *= p
    c, s = divmod(k, power)
    children = [{} for _ in range(power)]
    for x in remaining:
        children[x % power].setdefault(x % (p*power), x)
    start = next((i for i, sub in enumerate(children) if len(sub) == c), 0)
    extra = {(start + step) % power for step in range(1, s + 1)}
    chosen = []
    for i, sub in enumerate(children):
        needed = c + int(i in extra)
        assert len(sub) >= needed
        chosen.extend(list(sub.values())[:needed])
    assert len(chosen) == k and balanced(chosen, p, n)


def support_checks():
    samples = Counter()
    rng = Random(29)
    for p, n in [(2, 3), (3, 2), (2, 4), (3, 3), (5, 2)]:
        size = p ** n
        for k in range(1, size):
            power = 1
            while power * p <= k:
                power *= p
            c = k // power
            limit = (p-c+1) * (size//(p*power))
            if size <= 9:
                deleted = (holes for h in range(limit)
                           for holes in combinations(range(size), h))
                key = "exhaustive"
            else:
                deleted = (rng.sample(range(size), rng.randrange(limit)) for _ in range(30))
                key = "sampled"
            for holes in deleted:
                balanced_rows(sorted(set(range(size)).difference(holes)), p, n, k)
                samples[key] += 1
    return dict(samples)


if __name__ == "__main__":
    print("tree checks", tree_checks())
    print("balanced row construction", support_checks())
