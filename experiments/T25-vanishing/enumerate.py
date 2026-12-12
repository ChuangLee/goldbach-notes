"""Exact Fourier minor counts. Run with Python 3, no dependencies."""

import argparse
import sys
from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import comb, gcd, isqrt


def remainder(dividend, monic):
    a = list(dividend)
    for i in range(len(a) - 1, len(monic) - 2, -1):
        coeff = a[i]
        start = i - len(monic) + 1
        for j, b in enumerate(monic):
            a[start + j] -= coeff * b
    return a[:len(monic) - 1]


@lru_cache(None)
def cyclotomic(n):
    quotient = [-1] + [0] * (n - 1) + [1]
    for d in range(1, n):
        if n % d:
            continue
        divisor = cyclotomic(d)
        work = quotient
        quotient = [0] * (len(work) - len(divisor) + 1)
        for j in reversed(range(len(quotient))):
            coeff = work[j + len(divisor) - 1]
            quotient[j] = coeff
            for i, b in enumerate(divisor):
                work[j + i] -= coeff * b
        assert not any(work)
    return tuple(quotient)


def signed_counts(n, rows, cols):
    """Coefficients of the determinant in Z[X]/(X^n-1), in ascending order."""
    k = len(cols)
    values = [[1] + [0] * (n - 1)]
    for mask in range(1, 1 << k):
        size = mask.bit_count()
        coeffs = [0] * n
        pos = 0
        for j, col in enumerate(cols):
            bit = 1 << j
            if mask & bit:
                prev = values[mask ^ bit]
                shift = rows[size - 1] * col % n
                sign = (-1) ** (size - 1 + pos)
                for t, coeff in enumerate(prev):
                    coeffs[(t + shift) % n] += sign * coeff
                pos += 1
        values.append(coeffs)
    return values[-1]


def affine_orbits(n, k):
    unseen = set(combinations(range(n), k))
    result = []
    while unseen:
        rep = min(unseen)
        orbit = {tuple(sorted((u * x + a) % n for x in rep))
                 for u in range(1, n) if gcd(n, u) == 1 for a in range(n)}
        unseen.difference_update(orbit)
        result.append((rep, len(orbit)))
    assert sum(size for _, size in result) == comb(n, k)
    return result


def prefix_counts(points, mod):
    counts = [0] * mod
    for x in points:
        counts[x % mod] += 1
    sums = [0]
    for count in sorted(counts, reverse=True):
        sums.append(sums[-1] + count)
    return sums


def subgroup_cut(n, rows, cols):
    k = len(rows)
    for h in range(2, n):
        if n % h == 0:
            row_sums = prefix_counts(rows, h)
            col_sums = prefix_counts(cols, n // h)
            for i, row_sum in enumerate(row_sums):
                for j, col_sum in enumerate(col_sums):
                    if row_sum + col_sum > k + i * j:
                        return True
    return False


def primitive_root_of_order(n, prime):
    for x in range(1, prime):
        if pow(x, n, prime) == 1 and all(pow(x, d, prime) != 1
                                          for d in range(1, n) if n % d == 0):
            return x
    raise ValueError("the field has no such root")


def modular_det(n, rows, cols, prime, root):
    a = [[pow(root, r * c % n, prime) for c in cols] for r in rows]
    det = 1
    for j in range(len(rows)):
        pivot = next((i for i in range(j, len(rows)) if a[i][j]), None)
        if pivot is None:
            return 0
        if pivot != j:
            a[pivot], a[j] = a[j], a[pivot]
            det = -det
        det = det * a[j][j] % prime
        inverse = pow(a[j][j], -1, prime)
        for i in range(j + 1, len(rows)):
            scale = a[i][j] * inverse % prime
            a[i][j] = 0
            for t in range(j + 1, len(cols)):
                a[i][t] = (a[i][t] - scale * a[j][t]) % prime
    return det


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def enumerate_order(n, list_zeros):
    log = sys.stderr if list_zeros else sys.stdout
    fields = []
    for q in range(n + 1, 1000, n):
        if is_prime(q):
            fields.append((q, primitive_root_of_order(n, q)))
            if len(fields) == 2:
                break
    assert len(fields) == 2
    counts = Counter()
    exceptions = Counter()
    first = None
    print("M", n, "split primes", *(q for q, _ in fields), file=log)
    for k in range(1, n):
        orbits = affine_orbits(n, k)
        ap = tuple(range(k))
        for rows, row_weight in orbits:
            for cols, col_weight in orbits:
                coeffs = signed_counts(n, rows, cols)
                residues = remainder(coeffs, cyclotomic(n))
                zero = not any(residues)
                for q, root in fields:
                    check = sum(v * pow(root, i, q) for i, v in enumerate(residues))
                    assert check % q == modular_det(n, rows, cols, q, root)
                weight = row_weight * col_weight
                counts["total"] += weight
                counts["representatives"] += 1
                cut = subgroup_cut(n, rows, cols)
                assert zero or not cut
                if zero:
                    counts["zero"] += weight
                    counts["AP"] += weight * (ap in (rows, cols))
                    if list_zeros:
                        print(n, k, ",".join(map(str, rows)), ",".join(map(str, cols)),
                              weight, int(cut), sep="\t")
                    if cut:
                        counts["cut"] += weight
                    else:
                        exceptions[k] += weight
                        if first is None:
                            first = (k, rows, cols, coeffs)
    assert counts["total"] == comb(2 * n, n) - 2
    print("  total", counts["total"], "representatives", counts["representatives"],
          "zero", counts["zero"], "AP", counts["AP"], "cut", counts["cut"],
          "outside cut", sorted(exceptions.items()), file=log)
    if first:
        print("  first outside cut", first, file=log)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--zero-orbits", action="store_true",
                        help="write the zero-orbit TSV to stdout and summaries to stderr")
    args = parser.parse_args()
    if args.zero_orbits:
        print("M", "k", "row_rep", "col_rep", "multiplicity", "subgroup_cut", sep="\t")
    for order in range(2, 13):
        enumerate_order(order, args.zero_orbits)
