"""Exact ordered witnesses in the two totally real fields. Run with Python 3."""

import csv
from collections import Counter, defaultdict
from math import gcd, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent


def prime_sieve(limit):
    flags = bytearray(b"\x01") * (limit + 1)
    flags[:2] = b"\x00\x00"
    for p in range(2, isqrt(limit) + 1):
        if flags[p]:
            start = p * p
            flags[start::p] = bytes((limit - start) // p + 1)
    return flags


def quadratic_rows(limit):
    prime = prime_sieve(limit**2)
    inert_squares = {p*p: p for p in range(3, limit) if prime[p] and p % 8 in (3, 5)}
    masks = [0]
    for a in range(1, limit):
        max_b = isqrt((a*a - 1) // 2)
        bits = bytearray(max_b // 8 + 1)
        for b in range(max_b + 1):
            norm = a*a - 2*b*b
            p = inert_squares.get(norm)
            if prime[norm] or (p is not None and a % p == 0 and b % p == 0):
                bits[b // 8] |= 1 << (b % 8)
        masks.append(int.from_bytes(bits, "little"))

    for n in range(4, limit + 1, 2):
        nonnegative = rational = 0
        for a in range(1, n):
            both = masks[a] & masks[n-a]
            nonnegative += both.bit_count()
            rational += both & 1
        ordered = 2*nonnegative - rational
        mid = masks[n // 2]
        diagonal = mid & 1
        twisted = 2*mid.bit_count() - diagonal
        unordered = (ordered + diagonal) // 2
        free_points = ordered - rational - twisted + diagonal
        assert free_points >= 0 and free_points % 4 == 0
        assert (rational - diagonal) % 2 == (twisted - diagonal) % 2 == 0
        if n % 8 == 4:
            square = ((n // 2)**2 - 2) // 2
            pell = int(isqrt(square)**2 == square)
            assert (rational, diagonal, twisted) == (0, 0, 2*pell)
            assert ordered % 4 == 2*pell and unordered % 2 == pell
        yield n, ordered, rational, diagonal, twisted, unordered


def cubic_prime_fibres(limit):
    """Group prime a+b*theta+c*theta^2 in the open embedding box by (b,c)."""
    prime = prime_sieve(limit**3)
    inert_cubes = {p**3: p for p in range(2, limit) if prime[p] and p % 7 in (2, 3, 4, 5)}
    fibres = {}
    # Cauchy-Schwarz in the trace metric: |b|, |c| < (limit/2)*sqrt(6/7).
    bound = isqrt(3 * limit**2 // 14)
    for b in range(-bound, bound + 1):
        for c in range(-bound, bound + 1):
            tr = -b + 5*c
            second = -2*b*b - b*c + 6*c*c
            const = b**3 - b*b*c - 2*b*c*c + c**3
            entries = []
            # 0 < 3*a+tr < 3*limit.
            for a in range((-tr)//3 + 1, (3*limit-tr-1)//3 + 1):
                trace_x = 3*a + tr
                second_x = (3*a + 2*tr)*a + second
                if second_x <= 0 or 3*limit**2 - 2*limit*trace_x + second_x <= 0:
                    continue
                norm_x = ((a + tr)*a + second)*a + const
                if norm_x <= 0 or ((limit - trace_x)*limit + second_x)*limit - norm_x <= 0:
                    continue
                p = inert_cubes.get(norm_x)
                if prime[norm_x] or (p is not None and a % p == b % p == c % p == 0):
                    entries.append(a)
            if entries:
                fibres[b, c] = entries
    return fibres


def cubic_inert_counts(limit):
    prime = prime_sieve(limit)
    inert = [p for p in range(2, limit) if prime[p] and p % 7 in (2, 3, 4, 5)]
    allowed = set(inert)
    return {n: sum(n-p in allowed for p in inert if p < n) for n in range(4, limit+1, 2)}


def merge_congruences(x, a, y, b):
    """Intersect x (mod a) and y (mod b), returning one residue and its period."""
    g = gcd(a, b)
    if (y-x) % g:
        return None
    reduced = b // g
    step = (y-x)//g * pow(a//g, -1, reduced) % reduced if reduced > 1 else 0
    period = a * reduced
    return (x + a*step) % period, period


def cubic_crt_count(n):
    """Read the rational mark using only small divisors, CRT and interval lengths."""
    bound = isqrt(n-2)
    primes = prime_sieve(bound)
    subsets = [(1, 2, 1)]  # product, lowest admissible endpoint, inclusion-exclusion sign
    for p in range(2, bound+1):
        if primes[p]:
            subsets += [(d*p, p*p, -sign) for d, _, sign in subsets]
    inert = {2, 3, 4, 5}
    classes = [c for c in inert if (n-c) % 7 in inert]
    count = 0
    for d, lo, left_sign in subsets:
        for e, threshold, right_sign in subsets:
            hi = n-threshold
            if hi < lo:
                continue
            first = merge_congruences(0, d, n, e)
            if first is None:
                continue
            for c in classes:
                result = merge_congruences(*first, c, 7)
                if result is not None:
                    x, period = result
                    length = (hi-x)//period - (lo-1-x)//period
                    count += left_sign * right_sign * length
    return count


def cubic_rows(limit, descent):
    fibres = cubic_prime_fibres(limit)
    ordered = Counter()
    rational = Counter()
    for (b, c), entries in fibres.items():
        partners = fibres.get((-b, -c), ())
        for a in entries:
            for other in partners:
                n = a + other
                if n > limit:
                    break  # partners are in increasing order
                if n >= 4 and n % 2 == 0:
                    ordered[n] += 1
                    if b == c == 0:
                        rational[n] += 1
    for n in range(4, limit + 1, 2):
        diagonal = int(n//2 in fibres.get((0, 0), ()))
        assert rational[n] == descent[n] == cubic_crt_count(n)
        assert ordered[n] >= rational[n] and (ordered[n] - rational[n]) % 6 == 0
        assert (rational[n] - diagonal) % 2 == 0
        yield n, ordered[n], rational[n], diagonal, ordered[n] % 3


def write_rows(filename, header, rows):
    with (HERE / filename).open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def distributions(rows, classes, residue, modulus):
    counts = defaultdict(Counter)
    for row in rows:
        counts[classes(row)][residue(row) % modulus] += 1
    return {key: tuple(counts[key][i] for i in range(modulus)) for key in sorted(counts)}


def chi8(m):
    if m % 2 == 0:
        return 0
    return 1 if m % 8 in (1, 7) else -1


def main():
    quad = list(quadratic_rows(3000))
    write_rows("quadratic.csv", ("N", "r", "sigma", "tau", "sigma_tau", "u"), quad)
    for group in (lambda row: "all", lambda row: row[0] % 8, lambda row: chi8(row[0]//2)):
        print("quadratic u mod 2", distributions(quad, group, lambda row: row[-1], 2))
        print("quadratic r mod 4", distributions(quad, group, lambda row: row[1], 4))
    print("Pell targets", [n for n, r, *_ in quad if n % 8 == 4 and r % 4 == 2])

    descent = cubic_inert_counts(3000)
    cubic = list(cubic_rows(210, descent))
    write_rows("cubic.csv", ("N", "r", "sigma", "tau", "r_mod_3"), cubic)
    print("cubic CRT equalities checked:", len(cubic))
    for name, rows in (("direct", cubic), ("descent", descent.items())):
        for group in (lambda row: "all", lambda row: row[0] % 7):
            print("cubic r mod 3", name, distributions(rows, group, lambda row: row[1], 3))


if __name__ == "__main__":
    main()
