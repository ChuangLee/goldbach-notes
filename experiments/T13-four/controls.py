"""Fixed difference two and an even-Omega fake cofactor on the same height windows."""

import csv
from math import gcd, isqrt
from pathlib import Path

import numpy as np

from count import factor_labels, reduce_table, table, valid_pairs


SCALES = (10_000, 100_000, 1_000_000, 9_699_690, 10_000_000)
B = 12


def fake_labels(labels):
    """Keep primes, and label p*q*t with its smaller prime when p<q<t."""
    hi = len(labels) - 1
    primes = np.flatnonzero(labels == 1)
    fake = (labels == 1).astype(np.int32)
    for i, p in enumerate(primes):
        if p**3 >= hi:
            break
        last_q = primes.searchsorted(isqrt(hi // p), side="right")
        for j in range(i+1, last_q):
            pq = p * primes[j]
            last_t = primes.searchsorted(hi // pq, side="right")
            fake[pq * primes[j+1:last_t]] = p
    return fake


def twin_pairs(labels, scale):
    lo, hi = (scale + 2) // 3, 2 * scale // 3
    u = np.arange(lo+2, hi+1)
    left, right = labels[lo+2:hi+1], labels[lo:hi-1]
    rough = np.array([p**6 > scale for p in range(isqrt(hi)+1)])
    allowed = ((left == 1) | rough[left]) & ((right == 1) | rough[right])
    valid = allowed & (u % 2 == 1)  # gcd(u, u-2) = gcd(u, 2).
    return left[valid], right[valid]


def trial_types(value, scale):
    factors = []
    remainder = value
    p = 2
    while p*p <= remainder:
        while remainder % p == 0:
            factors.append(p)
            remainder //= p
        p += 1
    if remainder > 1:
        factors.append(remainder)
    if factors[0]**6 <= scale or len(set(factors)) != len(factors):
        return -1, -1
    if len(factors) == 1:
        return 0, 0
    idx = next((k for k in range(1, B) if factors[0]**(6*B) < scale**(B+2*k)), B)
    return idx if len(factors) == 2 else -1, idx if len(factors) == 3 else -1


def check_small(scale, twin, fake):
    lo, hi = (scale + 2) // 3, 2 * scale // 3
    types = {u: trial_types(u, scale) for u in range(lo, hi+1)}
    for computed, pos in ((twin, 0), (fake, 1)):
        brute = np.zeros_like(computed)
        for u in types:
            v = u-2 if pos == 0 else scale-u
            if v in types and gcd(u, v) == 1:
                i, j = types[u][pos], types[v][pos]
                if min(i, j) >= 0:
                    brute[i, j] += 1
        assert np.array_equal(computed, brute)


def main():
    labels = factor_labels(2*max(SCALES)//3)
    fake = fake_labels(labels)
    fields = ("C", "U", "V", "T11", "H_G", "D_times_C", "Mstar_times_C", "D_over_M")
    rows = []
    for scale in SCALES:
        twin_counts = table(scale, B, *twin_pairs(labels, scale))
        fake_counts = table(scale, B, *valid_pairs(fake, scale))
        if scale == min(SCALES):
            check_small(scale, twin_counts, fake_counts)
        record = {"scale": scale, "b": B}
        for name, counts in (("twin", twin_counts), ("lambda_fake", fake_counts)):
            totals, _ = reduce_table(scale, B, counts, complementary=False)
            record.update({f"{name}_{key}": totals[key] for key in fields})
        rows.append(record)
    with Path(__file__).with_name("controls.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
