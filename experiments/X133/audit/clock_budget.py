"""Enumerate exact attainable (runs, total occupancy) by binary set transforms."""
from itertools import product
from math import isqrt
import json


def instance(X, playlist=None):
    # p>X-3 has no tasks. Omitting these points preserves optimal costs.
    primes = [p for p in range(3, X - 2, 2)
              if all(p % a for a in range(3, isqrt(p) + 1, 2))]
    times = list(range(2 * ((X+3)//4), X + 1, 2)) if playlist is None else list(playlist)
    rows = [[(i, j) for i in range(len(primes)) for j in range(i, len(primes))
             if primes[i] + primes[j] == t] for t in times]
    return primes, times, rows


def by_sets(rows, n):
    """Bit at c*stride+a means exactly c runs and a occupied point-times."""
    N = 1 << n
    E = sum(map(len, rows))
    stride = len(rows) * n + 1
    limited = (1 << ((E + 1) * stride)) - 1
    stages = [[1] + [0] * (N - 1)]
    for row in rows:
        layer = stages[-1].copy()
        # Over all pairs S,T propagate S to T with |T minus S| new runs.
        for bit in (1 << i for i in range(n)):
            for start in range(0, N, 2 * bit):
                for left in range(start, start + bit):
                    a, b = layer[left], layer[left + bit]
                    layer[left] = a | b
                    layer[left + bit] = b | ((a << stride) & limited)
        edges = [(1 << i) | (1 << j) for i, j in row]
        stages.append([v << m.bit_count() if all(e & m for e in edges) else 0
                       for m, v in enumerate(layer)])
    reached = 0
    for v in stages[-1]:
        reached |= v
    best, frontier = stride, {}
    for c in range(E + 1):
        field = (reached >> (stride * c)) & ((1 << stride) - 1)
        if field:
            a = (field & -field).bit_length() - 1
            if a < best:
                frontier[c] = best = a

    def trace(c, a):
        route = []
        m = next(j for j, v in enumerate(stages[-1]) if v >> (c * stride + a) & 1)
        for t in range(len(rows), 0, -1):
            route.append(m)
            a -= m.bit_count()
            for old, v in enumerate(stages[t - 1]):
                d = c - (m & ~old).bit_count()
                if d >= 0 and v >> (d * stride + a) & 1:
                    c, m = d, old
                    break
            else:
                raise AssertionError("no predecessor")
        assert c == a == m == 0
        return route[::-1]

    return frontier, trace


def by_gaps(rows):
    """Separate brute force for small cases, enumerate a responsible end per edge."""
    E = sum(map(len, rows))
    minima = [0] + [None] * E
    choices = [tuple(product(*(tuple(dict.fromkeys(e)) for e in row))) for row in rows]
    for picks in product(*choices):
        last, gaps = {}, []
        for j, endpoints in enumerate(picks):
            for p in endpoints:
                if p in last:
                    gaps.append(j - last[p] - 1)
                last[p] = j
        cost = 0
        for k, g in enumerate(sorted(gaps), 1):
            cost += g
            if minima[k] is None or minima[k] > cost:
                minima[k] = cost
    return {E - k: E + a for k, a in enumerate(minima)
            if a is not None and (k == E or a != minima[k+1])}


def solve(X, playlist=None):
    primes, times, rows = instance(X, playlist)
    E = sum(map(len, rows))
    frontier, trace = by_sets(rows, len(primes))
    if E <= 15:
        assert frontier == by_gaps(rows)
    unsupported = [c for c, a in frontier.items()
                   if c-1 in frontier and c+1 in frontier and 2*a > frontier[c-1]+frontier[c+1]]
    checks = {}
    for c in sorted({j for i in unsupported for j in (i - 1, i, i + 1)}):
        masks = trace(c, frontier[c])
        assert sum(m.bit_count() for m in masks) == frontier[c]
        assert sum((m & ~old).bit_count() for m, old in zip(masks, [0] + masks)) == c
        assert all(m & ((1 << i) | (1 << j)) for m, row in zip(masks, rows) for i, j in row)
        checks[c] = [[p for i, p in enumerate(primes) if m & (1 << i)] for m in masks]
    return dict(X=X, times=times, edges=E, runs_to_occupancy=frontier,
                above_neighbor_chord=unsupported, deleted=checks, gaps_rechecked=(E <= 15))


def paired_window():
    full, times, _ = instance(60)
    worlds = [[3, 7, 37, 43, 47, 53], [3, 13, 37, 41, 43, 47]]
    controls, results = [], []
    for table in worlds:
        assert set(table) <= set(full)
        n = len(table)
        rows = [[(i, j) for i in range(n) for j in range(i, n) if table[i] + table[j] == t]
                for t in times]
        assert all(i != j for row in rows for i, j in row)
        degrees = sorted(sum(p in edge for row in rows for edge in row) for p in range(n))
        controls.append((list(map(len, rows)), degrees))
        frontier, trace = by_sets(rows, n)
        assert frontier == by_gaps(rows)
        masks = trace(2, frontier[2])
        results.append(dict(table=table, runs_to_occupancy=frontier,
                            two_runs=[[p for i, p in enumerate(table) if m & (1 << i)] for m in masks]))
    assert controls[0] == controls[1]
    assert [r["runs_to_occupancy"][2] for r in results] == [18, 12]
    assert [max(r["runs_to_occupancy"]) for r in results] == [8, 6]
    return dict(X=60, times=times, counts=controls[0][0], degrees=controls[0][1],
                worlds=results, gaps_rechecked=True)


if __name__ == "__main__":
    data = [solve(20), solve(20, (10, 14, 16, 18, 20)), solve(44)]
    assert data[-1]["above_neighbor_chord"] == [8]
    data.append(paired_window())
    print(json.dumps(data, ensure_ascii=False))
