"""Recount the T22 grid by least prime factors. Only opens the published CSVs for comparison."""

import csv
import math
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path

import numpy as np
from numba import njit
from scipy.integrate import quad


TARGETS = (100000, 131072, 510510, 1000000, 1048576, 3000000, 9699690,
           10000000, 67108864, 99999990, 100000000)
US = tuple(Fraction(s) for s in ("8", "4", "3", "2", "1.5", "1"))
DATA = Path(__file__).resolve().parents[1] / "T22-curvature"


def cutoff(n, u):
    a, b = u.as_integer_ratio()
    bound = n ** b
    z = int(n ** (b / a))
    while (z + 1) ** a <= bound:
        z += 1
    while z ** a > bound:
        z -= 1
    return z


@njit
def sieve(limit, root):
    least = np.zeros(limit + 1, np.uint16)
    for p in range(2, root + 1):
        if least[p] == 0:
            for m in range(p * p, limit + 1, p):
                if least[m] == 0:
                    least[m] = p
    return least


@njit
def histograms(n, least, cutoffs, bins):
    size = len(cutoffs)
    degree = np.zeros((n + 1, size), np.uint8)
    integers = np.zeros((size, bins), np.int64)
    reflected = np.zeros_like(integers)
    integers[:, 0] = 1  # m = 1
    for m in range(2, n + 1):
        q = int(least[m]) or m
        rest = m // q
        new_prime = rest % q != 0
        p = n - m
        in_sample = p >= 2 and least[p] == 0
        for i in range(size):
            j = degree[rest, i] + int(new_prime and q <= cutoffs[i])
            degree[m, i] = j
            integers[i, j] += 1
            if in_sample:
                reflected[i, j] += 1
    return integers, reflected


def coefficients(row):
    return list(map(int, np.trim_zeros(row, trim="b")))


def curvature(row, k):
    a, b, c = row[k-1:k+2]
    return math.log(b*b / (a*c)) if min(a, b, c) > 0 else None


@njit
def l7_histograms(targets, least, primes, bins):
    limit = targets.max()
    omega = np.zeros(limit + 1, np.uint8)
    parity = np.zeros_like(omega)
    for m in range(2, limit + 1):
        q = int(least[m]) or m
        rest = m // q
        omega[m] = omega[rest] + int(rest % q != 0)
        parity[m] = 1 - parity[rest]
    counts = np.zeros((len(targets), bins), np.int64)
    even = np.zeros_like(counts)
    for i, n in enumerate(targets):
        for p in primes:
            if p > n - 2:
                break
            m = n - p
            counts[i, omega[m]] += 1
            if parity[m] == 0:
                even[i, omega[m]] += 1
    return counts, even


def check_l7(least):
    consecutive = np.arange(6, 200001, 2)
    random = 2*np.random.default_rng(7).integers(1500000, 6000000, size=400)
    targets = np.concatenate((consecutive, random))
    limit = int(targets.max())
    primes = np.flatnonzero(least[2:limit+1] == 0) + 2
    counts, even = l7_histograms(targets, least, primes, limit.bit_length()+1)
    for group in (slice(0, len(consecutive)), slice(len(consecutive), None)):
        ns = targets[group]
        observed = []
        for rows in (counts[group], even[group]):
            failures = rows[:, 1:-1]**2 < rows[:, :-2]*rows[:, 2:]
            observed.append(int(failures.any(axis=1).sum()))
        real_failures = counts[group, 1:-1]**2 < counts[group, :-2]*counts[group, 2:]
        following_counts = counts[group, 2:][real_failures]
        n_complex = 0
        min_modulus, min_distance = (math.inf, 0), (math.inf, 0)
        max_angle = (-1., 0)
        pos_real_part, ratios = [], []
        for n, row in zip(ns, counts[group]):
            n = int(n)
            a, b, c = map(int, row[1:4])
            if min(a, b, c) > 0:
                ratios.append((b*b/(a*c), n))
            poly = np.trim_zeros(row[:0:-1], trim="f")
            roots = np.roots(poly)
            if not len(roots):
                continue
            n_complex += bool((abs(roots.imag) > 1e-9*np.maximum(1, abs(roots))).any())
            for root in roots:
                real, imag = float(root.real), float(root.imag)
                distance = math.hypot(real - min(1., max(0., real)), imag)
                min_modulus = min(min_modulus, (float(abs(root)), n))
                min_distance = min(min_distance, (distance, n))
                max_angle = max(max_angle, (math.atan2(abs(imag), -real), n))
            if roots.real.max() > 0:
                pos_real_part.append(n)
        print("L7 targets, real/selected failures, targets with nonreal roots",
              len(ns), *observed, n_complex)
        print("L7 largest next count at failures", following_counts.max(initial=0))
        print("L7 root extrema and targets with positive real part",
              min_modulus, min_distance, max_angle, pos_real_part)
        high = [pair for pair in ratios if pair[1] >= 100000]
        print("L7 ratio extrema (all and N >= 100000)",
              min(ratios), max(ratios), min(high), max(high))


def check_small_cases():
    def prime(p):
        return p >= 2 and all(p % i for i in range(2, math.isqrt(p) + 1))

    def complements(n):
        return [n-p for p in range(2, n-1) if prime(p)]

    data = complements(146)
    pairs = {edge: [m for m in data if m % math.prod(edge) == 0]
             for edge in combinations((5, 7, 11, 13), 2)}
    print("146, complements on edges", pairs)
    data = complements(26)
    print("26, samples and divisor counts", data,
          {d: sum(m % d == 0 for m in data) for d in (1, 3, 5, 7, 15, 21)})
    costs = (1,) * 3 + (3,) * 7
    print("Threshold faces", [sum(sum(face) <= 3 for face in combinations(costs, j))
                             for j in range(4)])
    print("32, complements", complements(32))


def check_sieve_constants():
    midpoint_upper = Fraction(0)
    for i in range(16):
        x = Fraction(2*i+1, 32)
        v = x / (2+x)
        series = sum(v**(2*j+1) / (2*j+1) for j in range(7))
        tail = v**15 / (15*(1-v*v))
        midpoint_upper += 2*(series+tail) / (16*(2+x))
    log3_lower = 2*sum(Fraction(1, 2)**(2*j+1) / (2*j+1) for j in range(9))
    assert midpoint_upper < Fraction(14730, 100000)
    assert log3_lower > Fraction(109861, 100000)
    assert Fraction(114730, 109861)**2 < Fraction(12, 11)
    # A lower integral bound uses the trapezoids of the same concave integrand.
    trapezoid_lower = Fraction(0)
    for i in range(17):
        x = Fraction(i, 16)
        v = x / (2+x)
        weight = 1 if i in (0, 16) else 2
        series = sum(v**(2*j+1) / (2*j+1) for j in range(7))
        trapezoid_lower += weight*2*series / (32*(2+x))
    v = Fraction(1, 2)
    log3_upper = log3_lower + 2*v**19 / (19*(1-v*v))
    assert trapezoid_lower > Fraction(14708, 100000)
    assert log3_upper < Fraction(109862, 100000)
    assert Fraction(114708, 109862)**2 > Fraction(13, 12)
    integral = quad(lambda x: math.log1p(x)/(2+x), 0, 1)[0]
    f4 = math.exp(np.euler_gamma)*math.log(3)/2
    F4 = math.exp(np.euler_gamma)*(1+integral)/2
    print("integral, midpoint upper, log3 lower, f(4), F(4), squared ratio",
          integral, float(midpoint_upper), float(log3_lower), f4, F4, (F4/f4)**2)


def main():
    check_small_cases()
    check_sieve_constants()
    least = sieve(max(TARGETS), math.isqrt(max(TARGETS)))
    measured = {}
    for n in TARGETS:
        cutoffs = np.array([cutoff(n, u) for u in US])
        integers, reflected = histograms(n, least, cutoffs, n.bit_length()+1)
        for i, u in enumerate(US):
            measured[n, u] = (cutoffs[i], coefficients(integers[i]), coefficients(reflected[i]))
    with (DATA / "grid.csv").open() as f:
        seen = set()
        for row in csv.DictReader(f):
            key = int(row["N"]), Fraction(row["u"])
            assert key not in seen
            seen.add(key)
            z, integers, c = measured[key]
            assert z == int(row["z"])
            assert integers == list(map(int, row["integer_counts"].split(",")))
            assert c == list(map(int, row["c"].split(",")))
        assert seen == measured.keys()

    valid, negative = Counter(), Counter()
    negatives_by_target = Counter()
    endpoints, expected = [], {}
    for (n, u), (z, integers, c) in measured.items():
        for k in range(1, len(c)-1):
            value = curvature(c, k)
            expected[n, u, k] = (z, c[k-1:k+2], value, curvature(integers, k))
            if value is not None:
                valid[u] += 1
                is_negative = c[k]**2 < c[k-1]*c[k+1]
                negative[u] += is_negative
                negatives_by_target[n, u] += is_negative
                if u == 1 and k == 2:
                    endpoints.append((value, n, c[k-1:k+2]))
        if n in (100000, 131072, 510510):
            print(n, u, z, c, [curvature(c, k) for k in range(1, len(c)-1)])
    with (DATA / "curvature.csv").open() as f:
        seen = set()
        for row in csv.DictReader(f):
            key = int(row["N"]), Fraction(row["u"]), int(row["k"])
            assert key not in seen
            seen.add(key)
            z, triple, value, integer_value = expected[key]
            assert z == int(row["z"])
            assert triple == [int(row[name]) for name in ("c_prev", "c", "c_next")]
            for name, result in (("kappa", value), ("integer_kappa", integer_value)):
                assert (row[name] == "") == (result is None)
                if result is not None:
                    assert math.isclose(result, float(row[name]), rel_tol=0, abs_tol=2e-14)
        assert seen == expected.keys()
    print("Verified grid and curvature rows", len(measured), len(expected))
    print("u, positive triples, negative curvatures", [(u, valid[u], negative[u]) for u in US])
    print("Full-length endpoints", min(endpoints), max(endpoints))
    print("Negative curvatures per target at u=3/2",
          [negatives_by_target[n, Fraction(3, 2)] for n in TARGETS])
    check_l7(least)


if __name__ == "__main__":
    main()
