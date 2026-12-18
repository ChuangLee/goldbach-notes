"""Finite integer and exact mixture checks for GAS.md. Python 3, no dependencies."""

from cmath import rect
from collections import Counter
from fractions import Fraction
from itertools import product
from math import exp, isqrt, log, sqrt, tau
from random import Random
import hashlib
import json


def smallest_factors(limit):
    spf = list(range(limit + 1))
    for p in range(2, isqrt(limit) + 1):
        if spf[p] == p:
            for n in range(p * p, limit + 1, p):
                if spf[n] == n:
                    spf[n] = p
    return spf


def decompose(n, spf):
    factors = []
    while n > 1:
        p = spf[n]
        exponent = 0
        while n % p == 0:
            n //= p
            exponent += 1
        factors.append((p, exponent))
    return factors


def smooth(x):
    return round(x, 9)


def moment_counts(table):
    # Repeated entries, and all four distinct, are intentionally separate.
    fourth = [n for n in table if n <= 4096]
    multiplicities = Counter(x * y for x in fourth for y in fourth)
    diagonals = 2 * len(fourth) ** 2 - len(fourth)
    off = sum(m * m for m in multiplicities.values()) - diagonals
    distinct = off - 2 * sum(multiplicities[x * x] - 1 for x in fourth)
    sixth = [n for n in table if n <= 1024]
    cubics = Counter(x * y * z for x, y, z in product(sixth, repeat=3))
    n = len(sixth)
    return {
        "at_4096": {"n": len(fourth), "diagonal": diagonals,
                    "extra": off, "four_distinct": distinct},
        "at_1024": {"n": n, "sixth": sum(m * m for m in cubics.values()),
                    "diagonal": 6*n*(n-1)*(n-2) + 9*n*(n-1) + n},
    }


def experiment(x, z, seed, blocks, lag):
    spf = smallest_factors(x)
    primes = [n for n in range(3, x + 1) if n == spf[n]]
    forbidden = [x // 4, x // 2, x]
    pool = [n for n in range(3, x + 1) if z < spf[n] <= z*z and spf[n] != n]
    # Only the finite exclusion test uses greedy deletion. No claim of HL at finite x.
    chooser = Random(seed)
    chooser.shuffle(pool)
    composite = set()
    for n in pool:
        if all(t != 2*n and t-n not in composite for t in forbidden):
            composite.add(n)
    n = min(len(primes), len(composite))
    tables = {"prime": sorted(chooser.sample(primes, n)),
              "composite": sorted(chooser.sample(sorted(composite), n))}
    assert n > 0
    assert all(spf[a] < a and a % 2 for a in tables["composite"])
    noise = Random(seed + 1)
    phases = {p: (tau * noise.random(), sqrt(2*lag) * noise.gauss(0, 1)) for p in primes}

    def observe(table):
        counts = Counter()
        start = [0j] * blocks
        moved = [0j] * blocks
        size_clock = 0
        for a in table:
            factors = decompose(a, spf)
            counts[sum(k*k for p, k in factors)] += 1
            base = sum(k * phases[p][0] for p, k in factors)
            shift = sum(k * phases[p][1] for p, k in factors)
            j = (a - 1) * blocks // x
            start[j] += rect(1.0, base)
            moved[j] += rect(1.0, base + shift)
            size_clock += exp(-lag * log(a) / log(x))
        def joint(offset):
            v = sum(start[j] * moved[(j+offset) % blocks].conjugate()
                    for j in range(blocks)) / n
            return [smooth(v.real), smooth(v.imag)]
        support = set(table)
        return {
            "sha256_csv": hashlib.sha256(",".join(map(str, table)).encode()).hexdigest(),
            "sum_counts": [sum(t-a in support for a in table) for t in forbidden],
            "beta_hist": sorted(counts.items()),
            "expected_circle": smooth(sum(m * exp(-lag*e)
                                         for e, m in counts.items()) / n),
            "expected_size_clock": smooth(size_clock / n),
            "one_pair": joint(0), "shift_one_block": joint(1),
            "products": moment_counts(table),
        }
    results = {name: observe(table) for name, table in tables.items()}
    assert not any(results["composite"]["sum_counts"])
    assert results["composite"]["expected_circle"] <= exp(-2*lag) + 1e-8
    assert abs(results["prime"]["expected_circle"] - exp(-lag)) < 1e-8
    return {"limit": x, "z": z, "forbidden": forbidden, "seed": seed,
            "blocks": blocks, "lag": lag, "n_per_table": n, **results}


def exact_mixture(times, extra, base, lo, delta):
    """Rates delta*(lo+j), lags measured in units log(1/base)/delta."""
    distances = sorted({abs(a-b) for a in times for b in times})
    polynomial = [Fraction(1)]
    for d in distances:
        out = [Fraction(0)] * (1 + len(polynomial))
        for j, c in enumerate(polynomial):
            out[j] -= base**d * c
            out[j+1] += c
        polynomial = out
    scale = sum(c for c in polynomial if c > 0)
    weights = [[max(0, sign*c) / scale for c in polynomial] for sign in [1, -1]]
    assert all(sum(w) == 1 for w in weights)
    rates = [delta*(lo+j) for j in range(len(polynomial))]
    assert min(rates) >= 6 and max(rates) <= 12
    readings = []
    for d in distances + [extra]:
        pair = [sum(w * base**((lo+j)*d) for j,w in enumerate(row)) for row in weights]
        assert (pair[0] == pair[1]) == (d in distances)
        readings.append({"lag_units": d, "exact": list(map(str, pair)),
                         "gap": str(abs(pair[0]-pair[1]))})
    return {"frame_units": times, "base": str(base),
            "lag_unit": smooth(log(1/base) / float(delta)), "rates": list(map(str, rates)),
            "weights": [list(map(str, row)) for row in weights], "readings": readings}


def main():
    report = {
        "test": "finite greedy support, common circular Brownian prime phases, one pair",
        "runs": [experiment(2**18, 17, 133, 512, 0.6),
                 experiment(2**19, 19, 13301, 1024, 0.4)],
        "exact": [exact_mixture([0,1], 2, Fraction(1,2), 2, Fraction(3)),
                  exact_mixture([0,1,3], 4, Fraction(4,5), 4, Fraction(3,2))],
    }
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
