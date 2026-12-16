"""Exact oriented-packet padding and entropy audit. Run python3 -B entropy_probe.py."""
import itertools
import json
import math
from collections import Counter, defaultdict


def complete_loads(labels, replicas):
    load = Counter(labels)
    pairs = {(x, y): replicas * replicas * cx * cy
             for x, cx in load.items() for y, cy in load.items()}
    return pairs


def symmetrize(pairs):
    """Exact minimum padded loads for fixed labels under all independent swaps."""
    orbit_max = Counter()
    for (x, y), count in pairs.items():
        key = tuple((min(a, b), max(a, b)) for a, b in zip(x, y))
        orbit_max[key] = max(orbit_max[key], count)
    result = {}
    for orbit, max_count in orbit_max.items():
        repeats = 2 ** sum(a == b for a, b in orbit)
        per_pair = ((max_count + repeats - 1) // repeats) * repeats
        choices = [[(a, b)] if a == b else [(a, b), (b, a)] for a, b in orbit]
        for pair in itertools.product(*choices):
            x, y = zip(*pair)
            result[x, y] = per_pair
    assert all(result[key] >= count for key, count in pairs.items())
    return result


def prefix_ledger(pairs, padded):
    total = sum(pairs.values())
    count = sum(padded.values())
    direct = sum((n / total) * math.log((n / total) / (padded[k] / count))
                 for k, n in pairs.items())
    a = len(next(iter(pairs))[0])
    chain_kl = hellinger = 0.0
    for i in range(a):
        base = defaultdict(Counter)
        completed = defaultdict(Counter)
        for source, table in ((pairs, base), (padded, completed)):
            for (x, y), n in source.items():
                table[x[:i], y[:i]][x[i], y[i]] += n
        for prefix, joint in base.items():
            fill = completed[prefix]
            assert all(fill.get((b, a), 0) == n for (a, b), n in fill.items())
            sx, sy = Counter(), Counter()
            n, m = sum(joint.values()), sum(fill.values())
            for (x, y), value in joint.items():
                sx[x] += value
                sy[y] += value
            assert all(value * n == sx[x] * sy[y] for (x, y), value in joint.items())
            div = sum((v / n) * math.log((v / n) / (fill[k] / m)) for k, v in joint.items())
            h2 = sum((math.sqrt(sx.get(j, 0)/n) - math.sqrt(sy.get(j, 0)/n))**2
                     for j in set(sx) | set(sy))
            assert h2 <= 4 * div + 1.e-9
            chain_kl += (n / total) * div
            hellinger += (n / total) * h2
    assert abs(direct - chain_kl) < 1.e-8
    assert direct <= math.log(count / total) + 1.e-8
    return {"real": total, "filled": count, "ratio": count / total,
            "kl": round(direct, 8), "h2_sum": round(hellinger, 8)}


def probe():
    examples = []
    for r, a in ((2, 2), (2, 4), (3, 3), (2, 6), (4, 3)):
        labels = list(itertools.product(range(r), repeat=a))
        for name, selected in (
            ("independent", labels),
            ("reused", [(j,) * a for j in range(r)]),
            ("parity", [x for x in labels if sum(x) % r == 0])):
            pairs = complete_loads(selected, 2 ** a)
            record = prefix_ledger(pairs, symmetrize(pairs))
            if name == "reused":
                assert record["ratio"] == (r + math.comb(r, 2) * (2 ** a)) / (r*r)
            if name == "independent":
                assert record["ratio"] == 1
            examples.append({"r": r, "a": a, "family": name,
                             "distinct_labels": len(selected), **record})
    # Enumerate every nonempty subset of all 3-bit labels and its product law.
    universe = list(itertools.product(range(2), repeat=3))
    no_fill = []
    for mask in range(1, 1 << len(universe)):
        labels = [x for i, x in enumerate(universe) if mask & (1 << i)]
        pairs = complete_loads(labels, 8)
        ledger = prefix_ledger(pairs, symmetrize(pairs))
        box = set(itertools.product(*(sorted(set(col)) for col in zip(*labels))))
        assert (ledger["ratio"] == 1) == (set(labels) == box)
        if ledger["ratio"] == 1:
            no_fill.append(mask)
    assert len(no_fill) == 3 ** 3
    return {"three_bit_subsets": 255, "no_padding": len(no_fill), "examples": examples}


if __name__ == "__main__":
    print(json.dumps(probe(), ensure_ascii=False, indent=2))
