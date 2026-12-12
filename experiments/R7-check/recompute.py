"""Recompute the finite T17 tables with trial division and integer multiplicities."""

from bisect import bisect_left, bisect_right
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import fsum, gcd, isqrt, log, prod


TABLE_TARGETS = (86, 10000, 100000, 510510, 1000000, 1048576, 2000000)


def prime_flags(limit):
    flags = bytearray(b"\1") * (limit + 1)
    flags[:2] = b"\0\0"
    for p in range(2, isqrt(limit) + 1):
        if flags[p]:
            flags[p * p :: p] = bytes((limit - p * p) // p + 1)
    return flags


is_prime = prime_flags(max(TABLE_TARGETS))
primes = [p for p, flag in enumerate(is_prime) if flag]
fifth_powers = [p**5 for p in primes]


@cache
def factors(n):
    out = []
    for p in primes:
        if p * p > n:
            break
        exponent = 0
        while n % p == 0:
            n //= p
            exponent += 1
        if exponent:
            out.append((p, exponent))
    if n > 1:
        out.append((n, 1))
    return tuple(out)


def audit(n, b=1, z=1):
    assert n > 6 * b and n % 2 == 0 and gcd(n, b) == 1 and z**5 <= n**3
    small_primes = prod(primes[:bisect_right(primes, z)])
    start = bisect_left(primes, (n + 3*b - 1) // (3*b))
    stop = bisect_right(primes, (n - 1) // (2*b))
    values = {n - b*r for r in primes[start:stop]
              if n % r and gcd(n - b*r, small_primes) == 1}
    total, terminal = Counter(), Counter()
    for v in values:
        for p, e in factors(v):
            total[p] += b*e
            if 9*p > 2*n:
                terminal[p] += b*e

    # Count multiples on the complement side at every small prime power.
    # This route uses neither a factorization nor an inverse in a residue class.
    max_v = 2*n // 3
    first_large = bisect_right(fifth_powers, n**3)
    columns = Counter()
    for p in primes[:first_large]:
        h = p
        while h <= max_v:
            first = (n // (2*h) + 1) * h
            hits = sum(v in values for v in range(first, max_v + 1, h))
            if hits:
                columns[p] += b*hits
            h *= p
    assert columns == {p: e for p, e in total.items() if p**5 <= n**3}, (n, b, z)

    # Enumerate (m,q) from the product inequalities, independently of "values".
    proper, paired = Counter(), Counter()
    min_q = primes[first_large]
    for m in range(1, max_v // min_q + 1, 2):
        if gcd(m, small_primes*n*b) != 1:
            continue
        a = max(first_large, bisect_right(primes, n // (2*m)))
        stop_q = bisect_right(primes, max_v // m)
        for q in primes[a:stop_q]:
            r, rem = divmod(n - m*q, b)
            if rem == 0 and is_prime[r] and n % r:
                (paired if m == 1 else proper)[q] += b
    assert total == columns + proper + paired, (n, b, z, "factor identity")
    assert terminal == paired == {v: b for v in values if is_prime[v]}, (n, b, z)
    return proper + paired, proper, paired


def divisors_and_weights(radius, extra):
    # Form the truncated Euler product by adjoining one prime at a time.
    weights = {1: Fraction(1)}
    for p in primes[:bisect_right(primes, radius)]:
        rho = 1 + (p in extra)
        local = Fraction(rho, p - rho)
        weights.update({d*p: g*local for d, g in weights.items() if d*p <= radius})
    return sum(weights.values())


def denominator_checks():
    cases = 0
    for radius in (5, 11, 17, 31, 64, 127):
        eligible = [p for p in (3, 5, 7, 11) if p <= radius]
        for count in range(len(eligible) + 1):
            for extra in combinations(eligible, count):
                # Exchange the e and n sums in sum_e u(e) H_{floor(R/e)}.
                harmonic_bound = Fraction(0)
                for n in range(1, radius + 1):
                    for d in range(1, radius // n + 1):
                        fac = factors(d)
                        if all(p in extra and e == 1 for p, e in fac):
                            harmonic_bound += Fraction(1, n*prod(p-2 for p, _ in fac))
                assert divisors_and_weights(radius, extra) >= harmonic_bound, (radius, extra)
                cases += 1
    return cases


def all_columns(values):
    columns = Counter()
    for v in values:
        for d in range(1, isqrt(v) + 1):
            if v % d == 0:
                columns[d] += 1
                if d*d != v:
                    columns[v // d] += 1
    return columns


def check_deletion(values, protected_limit, scale):
    removed = {v for v in values if is_prime[v]}
    after = all_columns(values - removed)
    changes = Counter(removed)
    changes[1] = len(removed)
    assert all_columns(values) == after + changes
    assert all(v > protected_limit and v**5 > scale**3 for v in removed)


def mass(vector):
    return fsum(e*log(p) for p, e in vector.items())


def main():
    exceptions = []
    for n in range(8, 4097, 2):
        large, _, pairs = audit(n)
        z = max(k for k in range(1, 8) if k**5 <= n**3)
        assert audit(n, z=z)[2] == pairs
        if large and not pairs:
            exceptions.append(n)
    print("2045 even targets, two cutoffs each. Positive large mass with no pair:", exceptions)
    print("Exact rational denominator comparisons:", denominator_checks())
    for n in range(8, 407, 2):
        half = range((n + 2) // 3, n // 2)
        check_deletion({n-p for p in half if is_prime[p] and n % p}, n // 2, n)
    for x in range(8, 208):
        check_deletion({p+2 for p in range(x, 2*x) if is_prime[p]}, x, x)
    print("All divisibility columns before/after deletion: 200 even targets and 200 twin windows.")

    fake_scales = []
    for n in TABLE_TARGETS[1:]:
        b = next(p for p in primes if p > log(n)**2 and n % p)
        assert audit(n, b, 13)[2] == audit(n, b)[2]
        fake_scales.append(b)
    print("Six weighted examples, b in table order:", fake_scales)

    print("N        B/H       C/B       z  rough proper  pairs")
    for n in TABLE_TARGETS:
        large, proper, pairs = audit(n)
        z = 7 if n == 86 else 31
        _, rough, survivors = audit(n, z=z)
        assert survivors == pairs
        print(f"{n:7d}  {6*mass(large)/n:.6f}  {mass(proper)/mass(large):.6f}"
              f"  {z:2d}  {rough.total():12d}  {pairs.total():5d}")


if __name__ == "__main__":
    main()
