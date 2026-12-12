"""Count the ordered T12 sample using integer cutoffs and complete factor lists."""

import argparse
import csv
import json
from bisect import bisect_right
from math import isqrt
from pathlib import Path

import numpy as np


TARGETS = (
    10_000, 30_030, 65_536, 100_000, 131_072, 300_300, 510_510,
    1_000_000, 1_000_002, 1_771_470, 2_097_152, 3_000_000,
    4_194_304, 6_006_000, 8_388_608, 9_699_690, 9_999_982, 10_000_000,
)
BINS = (4, 6, 8, 12, 16, 24, 32, 48)


def factor_labels(limit):
    """Zero denotes an excluded number, one a prime, and r a product r*q, r<q."""
    flags = np.ones(limit + 1, dtype=bool)
    flags[:2] = False
    for p in range(2, isqrt(limit) + 1):
        if flags[p]:
            flags[p*p::p] = False
    primes = np.flatnonzero(flags)
    labels = flags.astype(np.int32)
    for idx, p in enumerate(primes[:primes.searchsorted(isqrt(limit), side="right")]):
        stop = primes.searchsorted(limit // p, side="right")
        labels[p * primes[idx+1:stop]] = p
    return labels


def valid_pairs(labels, n):
    lo, hi = (n + 2) // 3, 2 * n // 3
    endpoints = np.arange(lo, hi + 1, dtype=np.int32)
    left = labels[lo:hi+1]
    right = left[::-1]
    rough = np.array([p**6 > n for p in range(isqrt(hi) + 1)])
    # A prime endpoint lies in J and exceeds the sixth root for n >= 4.
    assert lo**6 > n
    allowed = rough[left] | (left == 1)
    valid = allowed & allowed[::-1] & (np.gcd(endpoints, n) == 1)
    return left[valid], right[valid]


def bin_lookup(n, b, largest):
    # At boundary k, r^(6b) = n^(b+2k). Interior equality goes to the right.
    cuts = [n**(b + 2*k) for k in range(1, b)]
    return np.array([0, 0] + [
        1 + bisect_right(cuts, p**(6*b)) for p in range(2, largest + 1)
    ], dtype=np.int32)


def table(n, b, left, right):
    bins = bin_lookup(n, b, isqrt(2*n//3))
    cells = (b+1) * bins[left] + bins[right]
    return np.bincount(cells, minlength=(b+1)**2).reshape(b+1, b+1)


def reduce_table(n, b, counts, *, complementary=True):
    rows = counts.sum(axis=1).tolist()
    cols = counts.sum(axis=0).tolist()
    c, u, v = sum(rows), rows[0], cols[0]
    t11 = int(counts[0, 0])
    retained = [(i, j) for i in range(1, b) for j in range(1, b) if abs(i-j) >= 2]
    predicted_num = sum(rows[i]*cols[j] for i, j in retained)
    observed = sum(int(counts[i, j]) for i, j in retained)
    deficit_num = predicted_num - c * observed
    outside_num = (c-u)*(c-v) - predicted_num - c*(int(counts[1:, 1:].sum())-observed)
    assert deficit_num + outside_num == u*v - c*t11
    totals = dict(N=n, b=b, C=c, U=u, V=v, T11=t11,
                  T22=int(counts[1:, 1:].sum()), H_G=observed,
                  P_G_times_C=predicted_num, D_times_C=deficit_num,
                  Dout_times_C=outside_num, Mstar_times_C=u*v,
                  D_over_M=deficit_num/(u*v) if u*v else None,
                  Dout_over_M=outside_num/(u*v) if u*v else None,
                  slack_over_M=0.5-deficit_num/(u*v) if u*v else None,
                  cap_over_M=predicted_num/(u*v) if u*v else None)
    if complementary:
        assert np.array_equal(counts, counts.T)
        diluted_product = (u - t11) * (v - t11)
        diluted_deficit_num = predicted_num - (c - t11) * observed
        totals["Droll_D_over_M"] = diluted_deficit_num/diluted_product if diluted_product else None
    detail = dict(N=n, b=b, C=c, U=u, V=v, T11=t11, A=rows[1:], B=cols[1:],
                  H=counts[1:, 1:].tolist())
    return totals, detail


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--targets", type=int, nargs="+", default=TARGETS)
    parser.add_argument("--bins", type=int, nargs="+", default=BINS)
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    if any(n < 4 or n > 10**7 or n % 2 for n in args.targets):
        parser.error("targets must be even and in [4, 10^7]")
    if any(b < 4 for b in args.bins):
        parser.error("use at least four bins")
    labels = factor_labels(2 * max(args.targets) // 3)
    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / "summary.csv").open("w", newline="") as summary, (
        args.output / "cells.jsonl"
    ).open("w") as details:
        writer = None
        for n in args.targets:
            left, right = valid_pairs(labels, n)
            for b in args.bins:
                totals, detail = reduce_table(n, b, table(n, b, left, right))
                if writer is None:
                    writer = csv.DictWriter(summary, fieldnames=totals, lineterminator="\n")
                    writer.writeheader()
                writer.writerow(totals)
                details.write(json.dumps(detail, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
