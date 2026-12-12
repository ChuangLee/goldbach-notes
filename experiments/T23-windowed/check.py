"""Reproduce the T23 CSV on stdout. All reported ranks are exact."""

import csv
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from math import gcd, isqrt, prod

import numpy as np


TARGETS = (26, 50, 128, 210, 256, 1296, 4096)


def prime_table(limit):
    flags = [True] * (limit + 1)
    flags[0] = flags[1] = False
    for candidate in range(2, isqrt(limit) + 1):
        if flags[candidate]:
            for multiple in range(candidate * candidate, limit + 1, candidate):
                flags[multiple] = False
    return [n for n, prime in enumerate(flags) if prime]


def omega_table(limit, primes):
    # Each prime power dividing an integer contributes one to total Omega.
    omega = [0] * (limit + 1)
    for prime in primes:
        power = prime
        while power <= limit:
            for multiple in range(power, limit + 1, power):
                omega[multiple] += 1
            power *= prime
    return omega


def root_floor(n, u):
    lo, hi = 0, n + 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid**u <= n:
            lo = mid
        else:
            hi = mid
    return lo


def ramanujan(primes, t):
    return prod(p - 1 if t % p == 0 else -1 for p in primes)


def outer_column(x, period, weights, factors):
    counts = Counter()
    for t, mass in weights.items():
        counts[gcd(x - t, period)] += mass
    return sum(count * ramanujan(factors, e) for e, count in counts.items())


def recover_histogram(representative, period, weights, factors):
    residues = sorted(representative)
    system = []
    for r in residues:
        row = [ramanujan(factors, r - s) for s in residues]
        row.append(outer_column(representative[r], period, weights, factors))
        system.append([Fraction(value) for value in row])
    for i, pivot in enumerate(system):
        assert pivot[i] != 0  # Leading principal minors of K are positive.
        for row in system[i + 1:]:
            factor = row[i] / pivot[i]
            row[i:] = [x - factor * y for x, y in zip(row[i:], pivot[i:])]
    answer = {}
    for i in reversed(range(len(residues))):
        row = system[i]
        tail = sum(row[j] * answer[residues[j]] for j in range(i + 1, len(residues)))
        answer[residues[i]] = (row[-1] - tail) / row[i]
    return answer


def rank_over_q(matrix):
    rows = [list(map(int, row)) for row in matrix]
    if not rows:
        return 0
    height, width = len(rows), len(rows[0])
    rank = 0
    for col in range(width):
        pivot_at = next((i for i in range(rank, height) if rows[i][col]), None)
        if pivot_at is None:
            continue
        rows[rank], rows[pivot_at] = rows[pivot_at], rows[rank]
        pivot = rows[rank]
        for i in range(rank + 1, height):
            entry = rows[i][col]
            if not entry:
                continue
            common = gcd(pivot[col], entry)
            scale, subtract = pivot[col] // common, entry // common
            tail = [scale * x - subtract * y for x, y in zip(rows[i][col:], pivot[col:])]
            content = gcd(*tail)
            rows[i][col:] = [x // content for x in tail] if content > 1 else tail
        rank += 1
        if rank == height:
            break
    return rank


def exact_gram(rows):
    # Over the reals, A and A A^t have the same rank. Bound int64 products first.
    matrix = np.asarray(rows, dtype=np.int64)
    bound = int(np.abs(matrix).max()) if matrix.size else 0
    assert matrix.shape[1] * bound**2 < 2**63
    return matrix @ matrix.T


def modular_rank(matrix):
    prime = 65521
    work = matrix.copy() % prime
    rank = 0
    for col in range(work.shape[1]):
        choices = np.flatnonzero(work[rank:, col])
        if not len(choices):
            continue
        pivot_at = rank + choices[0]
        work[[rank, pivot_at], col:] = work[[pivot_at, rank], col:]
        inverse = pow(int(work[rank, col]), -1, prime)
        pivot = work[rank, col:] * inverse % prime
        below = work[rank + 1:, col:]
        factors = below[:, :1].copy()
        below[:] = (below - factors * pivot) % prime
        rank += 1
        if rank == work.shape[0]:
            break
    return rank


def certified_clipped_rank(table):
    if table.shape[1] <= 90:
        return rank_over_q(exact_gram(table.T))

    # All support points are odd. The gcd columns in the two row parities are disjoint.
    odd_rows, even_rows = table[::2], table[1::2]
    assert not (odd_rows.any(axis=0) & even_rows.any(axis=0)).any()
    answer = 0
    for block in (odd_rows, even_rows):
        nonzero_columns = block[:, block.any(axis=0)]
        height, width = nonzero_columns.shape
        if not width:
            continue
        subset = np.linspace(0, height - 1, min(height, 2 * width), dtype=int)
        lower_bound = modular_rank(nonzero_columns[subset])
        if lower_bound < width and len(subset) < height:
            lower_bound = modular_rank(nonzero_columns)
        if lower_bound == width:
            answer += width  # A nonzero minor mod a prime is nonzero over Q.
        else:
            answer += rank_over_q(exact_gram(nonzero_columns.T))
    return answer


def graph_data(points, a, b, endpoint):
    neighbors = defaultdict(list)
    for t, mark in zip(points, endpoint):
        left, right = (0, t % a), (1, t % b)
        neighbors[left].append((right, mark))
        neighbors[right].append((left, mark))

    potentials = {}
    components = 0
    readable = True
    for root in neighbors:
        if root in potentials:
            continue
        components += 1
        potentials[root] = 0
        stack = [root]
        while stack:
            vertex = stack.pop()
            for other, mark in neighbors[vertex]:
                required = mark - potentials[vertex]
                if other in potentials:
                    if potentials[other] != required:
                        readable = False
                else:
                    potentials[other] = required
                    stack.append(other)
    return components, len(neighbors) - components, potentials if readable else None


def outer_table_metrics(n, period, primes, weights):
    # The integer lag indexes small arrays even when the primorial exceeds int64.
    last_row = min(n, period)
    gcd_at = [gcd(lag, period) for lag in range(last_row + 1)]
    classes = {e: i for i, e in enumerate(sorted(set(gcd_at)))}
    class_at = np.array([classes[e] for e in gcd_at])
    distance_at = np.array([sum(lag % p != 0 for p in primes) for lag in range(last_row + 1)])
    points = np.array(sorted(weights), dtype=np.int64)
    masses = np.array([weights[int(s)] for s in points], dtype=np.int64)

    table = np.zeros((last_row, len(classes)), dtype=np.int64)
    radius = 0
    for x in range(1, last_row + 1):
        lags = np.abs(points - x)
        if len(points):
            radius = max(radius, int(distance_at[lags].min()))
        np.add.at(table[x - 1], class_at[lags], masses)
    return certified_clipped_rank(table), radius if len(points) else ""


def examine(n, u, small_primes, world, sample):
    period = prod(small_primes)
    weights = Counter(m % period for m in sample)
    points = sorted(weights)
    a, b = gcd(period, 66), gcd(period, 70)
    marked = [int(gcd(n - t, period) == 1) for t in points]
    components, graph_rank, potentials = graph_data(points, a, b, marked)
    readable = potentials is not None

    rows = []
    side_sizes = []
    recovered = 0 if readable else ""
    for side, d in enumerate((a, b)):
        factors = [p for p in small_primes if d % p == 0]
        representative = {t % d: t for t in points}
        occupied = sorted(representative)
        margins = recover_histogram(representative, period, weights, factors)
        histogram = Counter(m % d for m in sample)
        assert margins == dict(histogram)
        if readable:
            recovered += sum(potentials[side, r] * mass for r, mass in margins.items())
        side_sizes.append(len(occupied))
        for r in occupied:
            rows.append([ramanujan(factors, r - t) for t in points])
        for x in (0, 1, (n + 1) // 2, n):
            spectral = outer_column(x, period, weights, factors)
            direct = sum(count * ramanujan(factors, x - r) for r, count in histogram.items())
            assert spectral == direct
            if x == 0:
                assert spectral == (-1)**len(factors) * len(sample)

    gram = exact_gram(rows + [marked])
    left, right = side_sizes
    assert rank_over_q(gram[:left, :left]) == left
    assert rank_over_q(gram[left:-1, left:-1]) == right
    measured = rank_over_q(gram[:-1, :-1])
    augmented = rank_over_q(gram)
    assert graph_rank == measured and (measured == augmented) == readable
    endpoint = sum(weights[t] * mark for t, mark in zip(points, marked))
    assert endpoint == sum(gcd(n - m, period) == 1 for m in sample)
    assert not readable or recovered == endpoint
    clipped_rank, radius = outer_table_metrics(n, period, small_primes, weights)
    ambient_rank = 2**len(small_primes) if points else 0
    assert clipped_rank <= min(ambient_rank, n)
    if n >= period:
        assert clipped_rank == ambient_rank
    if u == 2 and world == "prime_even":
        assert endpoint == 0

    return dict(N=n, u=u, z_floor=root_floor(n, u), P=period, world=world, mass=len(sample),
                points=len(points), a=a, b=b, left=left, right=right, components=components,
                rank=measured, nullity=len(points) - measured, augmented_rank=augmented,
                readable=int(readable), endpoint=endpoint, recovered=recovered, ambient_rank=ambient_rank,
                clipped_rank=clipped_rank, rho_X=len(small_primes) if points else "", rho_J=radius)


def check_selector(n, small_primes, omega):
    for m in range(1, n + 1):
        cofactor = m
        zero_count = excess = 0
        for q in small_primes:
            if cofactor % q:
                continue
            zero_count += 1
            cofactor //= q
            while cofactor % q == 0:
                excess += 1
                cofactor //= q
        assert cofactor == 1 or omega[cofactor] == 1
        assert zero_count + excess + int(cofactor > 1) == omega[m]


def check_hand_examples():
    p = 30
    support = [m for m in range(1, 14) if gcd(m, p) == 1]
    assert graph_data(support, 6, 10, [0] * len(support))[:2] == (1, 4)
    codes = ([1, 17], [7, 11])
    for x in range(p):
        for factors in ([2, 3], [2, 5]):
            sums = [sum(ramanujan(factors, x - m) for m in code) for code in codes]
            assert sums[0] == sums[1]
    assert [sum(gcd(26 - m, p) == 1 for m in code) for code in codes] == [0, 1]
    assert outer_table_metrics(2, 6, [2, 3], {1: 1}) == (2, 2)


def main():
    check_hand_examples()
    primes = prime_table(max(TARGETS))
    omega = omega_table(max(TARGETS), primes)
    writer = None
    for n in TARGETS:
        for u in (4, 3, 2):
            small_primes = [p for p in primes if p**u <= n]
            period = prod(small_primes)
            units = [m for m in range(1, n + 1) if gcd(m, period) == 1]
            rough_primes = [p for p in primes if p <= n - 2 and p**u > n]
            even_primes = [p for p in rough_primes if omega[n - p] % 2 == 0]
            if u == 2:
                check_selector(n, small_primes, omega)
            for world, sample in (("unit", units), ("prime", rough_primes), ("prime_even", even_primes)):
                record = examine(n, u, small_primes, world, sample)
                if writer is None:
                    writer = csv.DictWriter(sys.stdout, fieldnames=record.keys(), lineterminator="\n")
                    writer.writeheader()
                writer.writerow(record)


if __name__ == "__main__":
    main()
