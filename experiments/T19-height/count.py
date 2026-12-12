#!/usr/bin/env python3
"""Reproduce the ordered-pair counts and the two ratios in RESULTS.md."""

from math import isqrt

import numpy as np


MODULI = (2, 3, 4, 6, 8, 12, 24)


def prime_sieve(limit):
    prime = np.ones(limit + 1, dtype=np.bool_)
    prime[:2] = False
    for p in range(2, isqrt(limit) + 1):
        if prime[p]:
            prime[p*p::p] = False
    return prime


def omega_sieve(limit, prime):
    omega = np.zeros(limit + 1, dtype=np.uint8)
    for p in map(int, np.flatnonzero(prime[:limit + 1])):
        power = p
        while power <= limit:
            omega[power::power] += 1
            power *= p
    return omega


def pair_histogram(n, omega):
    width = n.bit_length() + 1
    counts = np.zeros(width * width, dtype=np.int64)
    for lo in range(1, n, 262144):
        hi = min(n, lo + 262144)
        left = omega[lo:hi].astype(np.int32)
        right = omega[n-hi+1:n-lo+1][::-1]
        counts += np.bincount(left * width + right, minlength=counts.size)
    counts = counts.reshape(width, width)
    assert counts.sum() == n - 1 and np.array_equal(counts, counts.T)
    return counts


def trial_omega(n):
    d, count = 2, 0
    while d * d <= n:
        while n % d == 0:
            count += 1
            n //= d
        d += 1
    return count + int(n > 1)


def check_small(omega):
    values = [0] + [trial_omega(n) for n in range(1, 257)]
    assert np.array_equal(omega[1:257], values[1:])
    for n in range(4, 257, 2):
        hist = pair_histogram(n, omega)
        for k in MODULI:
            expected = sum(values[a] % k == values[n-a] % k == 1 for a in range(1, n))
            mixed = sum(values[a] == 1 and values[n-a] % k == 1 for a in range(1, n))
            assert hist[1::k, 1::k].sum() == expected
            assert hist[1, 1::k].sum() == mixed


def main():
    limit = 10_010_000
    prime = prime_sieve(limit)
    large_primes = [lo + int(np.flatnonzero(prime[lo:])[0]) for lo in (500_000, 5_000_000)]
    targets = sorted({1_000_000, 2**20, 9_699_690, 10_000_000, *(2*p for p in large_primes)})
    assert max(targets) <= limit
    omega = omega_sieve(max(targets), prime)
    check_small(omega)
    print("| N | k | C | C k²/(N−1) | P | P k/π(<N) |")
    print("|---:|---:|---:|---:|---:|---:|")
    for n in targets:
        hist = pair_histogram(n, omega)
        pi = int(prime[:n].sum())
        assert hist[1].sum() == pi
        for k in MODULI:
            count = int(hist[1::k, 1::k].sum())
            mixed = int(hist[1, 1::k].sum())
            if 2 ** (k + 1) >= n:
                assert count == mixed == hist[1, 1]
            assert count % 2 == int(int(omega[n//2]) % k == 1)
            print(f"| {n} | {k} | {count} | {count*k*k/(n-1):.4f} | {mixed} | {mixed*k/pi:.4f} |")


if __name__ == "__main__":
    main()
