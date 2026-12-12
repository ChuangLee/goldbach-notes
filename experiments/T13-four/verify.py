"""Recount small targets by division and a large H matrix by coefficient congruences."""

import csv
import json
from math import gcd, isqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent


def prime_flags(hi):
    flags = bytearray([1]) * (hi + 1)
    flags[0:2] = bytes(2)
    for p in range(2, isqrt(hi) + 1):
        if flags[p]:
            flags[p*p::p] = bytes((hi - p*p) // p + 1)
    return flags


def which_bin(p, n, b):
    for k in range(1, b):
        if p**(6*b) < n**(b + 2*k):
            return k
    return b


def classify(v, n, b):
    for p in range(2, isqrt(v) + 1):
        if v % p == 0:
            q = v // p
            if p**6 <= n or q == p or any(q % t == 0 for t in range(2, isqrt(q) + 1)):
                return -1
            return which_bin(p, n, b)
    return 0


def by_division(n, b):
    counts = [[0] * (b + 1) for _ in range(b + 1)]
    for u in range((n + 2) // 3, 2 * n // 3 + 1):
        v = n - u
        if gcd(u, v) != 1:
            continue
        i, j = classify(u, n, b), classify(v, n, b)
        if min(i, j) >= 0:
            counts[i][j] += 1
    return counts


def by_coefficients(n, b):
    lo, hi = (n + 2) // 3, 2*n // 3
    flags = prime_flags(hi)
    coeffs = [(p, which_bin(p, n, b) - 1) for p in range(2, isqrt(hi) + 1)
              if flags[p] and p**6 > n and n % p]
    h = [[0] * b for _ in range(b)]
    for r, i in coeffs:
        for s, j in coeffs:
            if r == s:
                continue
            low = max(r + 1, (lo+r-1)//r)
            high = min(hi, n-s*(s+1)) // r
            first = low + (n*pow(r, -1, s) - low) % s
            for x in range(first, high+1, s):
                if flags[x]:
                    v = n - r*x
                    if flags[v//s] and gcd(n, v) == 1:
                        h[i][j] += 1
    return h


def main():
    rows = [json.loads(line) for line in (ROOT / "cells.jsonl").read_text().splitlines()]
    with (ROOT / "summary.csv").open() as stream:
        summary = {(int(row["N"]), int(row["b"])): row for row in csv.DictReader(stream)}
    for item in rows:
        n, b = item["N"], item["b"]
        row = summary[n, b]
        h, a, cols = item["H"], item["A"], item["B"]
        c, u, v, t = item["C"], item["U"], item["V"], item["T11"]
        good = [(i, j) for i in range(b-1) for j in range(b-1) if abs(i-j) >= 2]
        p = sum(a[i]*cols[j] for i, j in good)
        hits = sum(h[i][j] for i, j in good)
        assert c == u + sum(a) == v + sum(cols)
        assert t == u + v - c + sum(map(sum, h))
        assert p == int(row["P_G_times_C"]) and hits == int(row["H_G"])
        assert p - c*hits == int(row["D_times_C"])
        assert int(row["Dout_times_C"]) + p - c*hits == u*v - c*t
        if n in (10_000, 30_030):
            brute = by_division(n, b)
            assert [sum(line) for line in brute] == [u] + a
            assert list(map(sum, zip(*brute))) == [v] + cols
            assert brute[0][0] == t and [line[1:] for line in brute[1:]] == h
        if (n, b) == (10_000_000, 12):
            assert by_coefficients(n, b) == h
    assert len(rows) == len(summary)
    print(f"{len(rows)} exact budget checks, two trial-division targets in every grid, "
          "and the coefficient recount at N=10000000, b=12 passed.")


if __name__ == "__main__":
    main()
