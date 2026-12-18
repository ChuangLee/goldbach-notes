"""Enumerate the two plane pairs in CLOCK.md. No third-party packages."""
from collections import Counter
from itertools import product, combinations, combinations_with_replacement
from math import isqrt
import json


def instance(q, m, all_active, hard):
    # Tags are binary. A block has m labels. Direction q denotes vertical.
    directions = {}
    for j in range(m):
        for block, slope in enumerate(
            [0, q, j + 1, m + j + 1] if all_active else [0, m + j + 1, j + 1]
        ):
            if hard:
                block = ({1: 2, 2: 1} if all_active else {0: 1, 1: 0}).get(block, block)
            directions[m * block + j] = slope

    def point(c, s, u):
        return (0, u, c) if s == q else (u, u * s % q, c)

    table = [point(c, s, u) for c, s in directions.items() for u in range(q)]
    totals, diagonal = Counter(), Counter()
    rows = {xy: [] for xy in product(range(q), repeat=2)}
    for a, b in combinations_with_replacement(table, 2):
        x, y = (a[0] + b[0]) % q, (a[1] + b[1]) % q
        h = a[2] ^ b[2]
        totals[x, y, h] += 1
        if a == b:
            diagonal[x, y, h] += 1
        if h == 2 * m:
            rows[x, y].append((a, b))
    attendance = {p: [] for p in table}
    for t, edges in rows.items():
        assert len(edges) == m * (1 + all_active)
        assert len(set(v for e in edges for v in e)) == 2 * len(edges)
        for e in edges:
            for v in e:
                attendance[v].append(t)
    degrees = Counter(len(r) for r in attendance.values())
    assert degrees == Counter({q: 2 * m * q * (1 + all_active), 0: m * q * (not all_active)})
    return directions, rows, (totals, diagonal), Counter(map(tuple, attendance.values())), degrees


def check(q, all_active):
    m = 1 << (((q - 1) // 2).bit_length() - 1)
    first, easy, full_a, incidence_a, degrees_a = instance(q, m, all_active, False)
    last, hard, full_b, incidence_b, degrees_b = instance(q, m, all_active, True)
    assert full_a == full_b and degrees_a == degrees_b
    assert (incidence_a == incidence_b) == all_active
    # In the hard rows retain only matching edges with two unique directions.
    active = {}
    for t, edges in hard.items():
        active[t] = {
            v for e in edges if all(last[p[2]] not in (0, q) for p in e) for v in e
        }
        assert len(active[t]) == 2 * m
    overlap = max(len(active[t] & active[u]) for t, u in combinations(active, 2))
    assert overlap == 1

    # Every square of side b can hold the easy endpoints simultaneously.
    b = isqrt(q) if all_active else q
    def tile(t):
        return (t[0] // b, t[1] // b) if all_active else (0, t[1])

    held = {}
    for t, edges in easy.items():
        for e in edges:
            p, = [v for v in e if first[v[2]] not in (0, q)]
            held.setdefault(tile(t), set()).add(p)
    runs, peak, prev = 0, 0, set()
    for t in sorted(easy, key=tile):
        current = held[tile(t)]
        assert all(a in current or b0 in current for a, b0 in easy[t])
        runs += len(current - prev)
        peak = max(peak, len(current))
        prev = current
    E = sum(map(len, easy.values()))
    if all_active:
        assert runs <= 2 * m * q * ((q + b - 1) // b) and peak <= 2 * m * b
    else:
        assert runs == m * q and peak == m
    return dict(q=q, m=m, all_active=all_active, group_size=4*m*q*q, points=q*len(first),
                totals_equal=True, diagonal_equal=True, incidence_equal=(incidence_a == incidence_b),
                degrees=dict(sorted(degrees_a.items())), edges=E, easy_runs=runs, easy_peak=peak,
                hard_distinct_edges=m*q*q, hard_distinct_max_overlap=overlap)


if __name__ == "__main__":
    print(json.dumps([check(q, flag) for q in (5, 11, 17) for flag in (False, True)],
                     indent=2, sort_keys=True))
