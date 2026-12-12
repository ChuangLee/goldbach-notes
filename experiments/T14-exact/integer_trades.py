"""Replay integer zero-removal certificates for actual sigma-energy histograms.

python3 integer_trades.py          # verify the distributed certificate
python3 integer_trades.py --build  # regenerate certificate and summary, then verify
"""

import argparse
import csv
import gzip
import hashlib
import json
from fractions import Fraction
from math import isqrt
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
CERT = HERE / "integer-trades.json.gz"
SUMMARY = HERE / "integer-trades.csv"


def cases():
    for n in (1000, 10000, 12346, 100000, 510510, 524288, 720720, 999984, 999998, 1000000):
        for window in ("full", "central"):
            retain = n > 1000 and not (n == 10000 and window == "central")
            yield n, window, 2, retain
    for window in ("full", "central"):
        yield 1000000, window, 12, True


def endpoint_energies(limit, by_pairs):
    """Entry i is the sum of nontrivial proper divisors of odd n = 2i+1."""
    f = np.zeros((limit + 1) // 2, dtype=np.int64)
    if by_pairs:  # Independent reconstruction for replay: unordered d*e=n, d,e>1.
        for d in range(3, isqrt(limit) + 1, 2):
            f[d*d // 2] += d
            stream = f[(d * (d+2)) // 2::d]
            stream += d + np.arange(d+2, d+2 + 2*len(stream), 2)
    else:  # Construction: each odd proper divisor d contributes once to 3d,5d,...
        for d in range(3, limit // 3 + 1, 2):
            f[(3*d - 1) // 2::d] += d
    return f


def original_histogram(n, window, f):
    first = 3 if window == "full" else max(3, (n + 2) // 3)
    # Odd a >= first, with strict a < N/2 in both windows.
    i = np.arange(first // 2, (n // 2 - 2) // 2 + 1)
    return np.bincount(f[i] + f[n // 2 - 1 - i])


def find_trades(actual, step, retain):
    """A record x,y,m replaces m copies of (0,2x+y,x+2y) by (x,y,2x+2y)."""
    scaled = actual[::step]
    positive = np.flatnonzero(scaled[1:]) + 1
    available = scaled.copy()
    if retain:
        available[positive] -= 1
    pending = int(actual[0])
    trades = []

    def try_pairs(x, y):
        nonlocal pending
        r, s, t = 2*x + y, x + 2*y, 2*(x+y)
        allowed = (scaled[x] > 0) & (scaled[y] > 0) & (scaled[t] > 0)
        allowed &= (available[r] > 0) & (available[s] > 0)
        indices = np.flatnonzero(allowed)
        capacity = np.minimum(available[r[indices]], available[s[indices]])
        capacity[r[indices] == s[indices]] //= 2
        for j in indices[np.argsort(-capacity, kind="stable")]:
            p, q = r[j], s[j]
            cap = available[p] // 2 if p == q else min(available[p], available[q])
            m = int(min(cap, pending))
            if not m:
                continue
            available[p] -= m
            available[q] -= m
            available[x[j]] += m
            available[y[j]] += m
            available[t[j]] += m
            trades.append([int(step*x[j]), int(step*y[j]), m])
            pending -= m
            if pending == 0:
                break

    for ratio in range(1, 11):
        if not pending:
            break
        x = np.arange(1, (len(scaled)-1) // (2*ratio+2) + 1)
        try_pairs(x, ratio*x)
    anchors = positive[np.argsort(-scaled[positive], kind="stable")]
    for a in anchors[:3000]:
        if not pending:
            break
        last = (len(scaled) - 1) // 2 - a
        y = positive[:positive.searchsorted(last, side="right")]
        try_pairs(np.full_like(y, a), y)
    return trades


def moments(h):
    # Bound every running sum in int64; all summands are nonnegative.
    if int(h.sum()) * (len(h) - 1)**2 >= 2**63:
        raise OverflowError("moment exceeds safe NumPy integer bound")
    levels = np.arange(len(h), dtype=np.int64)
    return [int(h.sum()), int(h @ levels), int(h @ (levels*levels))]


def replay(n, window, step, retain, actual, trades):
    h = actual.copy()
    for x, y, m in trades:
        assert x > 0 and y > 0 and x % step == y % step == 0 and m > 0
        r, s, t = 2*x+y, x+2*y, 2*(x+y)
        assert t < len(h) and all(actual[k] for k in (x, y, r, s, t))
        assert r + s == x + y + t and r*r + s*s == x*x + y*y + t*t
        assert h[0] >= m
        assert h[r] - int(retain) >= m * (1 + (r == s))
        assert h[s] - int(retain) >= m * (1 + (r == s))
        h[0] -= m
        h[r] -= m
        h[s] -= m
        h[x] += m
        h[y] += m
        h[t] += m
    assert np.all(h >= 0)
    assert np.all(h[actual == 0] == 0)
    if retain:
        assert np.array_equal(h[1:] > 0, actual[1:] > 0)
    for residue in range(step):
        assert h[residue::step].sum() == actual[residue::step].sum()
        if residue:
            assert np.array_equal(h[residue::step], actual[residue::step])
    mass, first, second = moments(actual)
    assert [mass, first, second] == moments(h)
    digest = hashlib.sha256(json.dumps(trades, separators=(",", ":")).encode()).hexdigest()
    return dict(N=n, window=window, step=step, reserve_one=int(retain),
                initial_zeros=int(actual[0]), remaining_zeros=int(h[0]),
                records=len(trades), lost_positive_levels=int(np.count_nonzero((actual[1:] > 0) & (h[1:] == 0))),
                mass=mass, first=first, second=second, trades_sha256=digest)


def extra_multiset_possible(allowed, count, first, second):
    """Bit t of dp[j][s] means j shifted positive levels attain (s,t)."""
    origin = min(allowed)
    target_sum = first - count*origin
    target_square = second - 2*origin*first + count*origin**2
    if min(target_sum, target_square) < 0:
        return False
    increments = [a-origin for a in allowed
                  if a-origin <= target_sum and (a-origin)**2 <= target_square]
    keep_bits = (1 << (target_square+1)) - 1
    prev = [0] * (target_sum+1)
    prev[0] = 1
    for _ in range(count):
        following = [0] * (target_sum+1)
        for d in increments:
            for s in range(target_sum-d+1):
                if prev[s]:
                    following[s+d] |= (prev[s] << (d*d)) & keep_bits
        prev = following
    return bool(prev[target_sum] & (1 << target_square))


def check_small_integrality(f):
    """At N=1000 a complete positive support detects at least three zeros."""
    h = original_histogram(1000, "central", f)
    even = h[::2]
    allowed = [int(a) for a in np.flatnonzero(even[1:]) + 1]
    # 83 positions in the window. Odd levels remain unchanged. Baseline: one
    # copy of each actual positive even level, measured in units of two.
    odd_count = int(h[1::2].sum())
    slots = 83 - odd_count - len(allowed)
    first = sum(a * (int(even[a])-1) for a in allowed)
    second = sum(a*a * (int(even[a])-1) for a in allowed)
    assert (len(allowed), odd_count, slots, first, second) == (63, 4, 16, 648, 79124)
    assert [extra_multiset_possible(allowed, slots-z, first, second) for z in range(4)] == [
        False, False, False, True
    ]
    extras = [21]*5 + [27]*5 + [65, 100, 243]
    assert len(extras) == slots-3 and set(extras) <= set(allowed)
    assert sum(extras) == first and sum(x*x for x in extras) == second

    rational = {21: Fraction(30677,2556), 57: Fraction(7411,2232),
                305: Fraction(11933,17608)}
    assert rational.keys() <= set(allowed)
    assert all(value > 0 for value in rational.values())
    assert [sum(a**j*m for a, m in rational.items()) for j in range(3)] == [slots, first, second]

    # Dropping the requirement that every observed positive level survives
    # permits a zero-free integer witness. These are the full even multiplicities.
    sparse = {21:9, 24:1, 27:1, 33:1, 58:29, 72:1, 85:1, 119:1, 180:31, 297:1, 305:3}
    assert sparse.keys() <= set(allowed)
    assert [sum(a**j*m for a, m in sparse.items()) for j in range(3)] == moments(even)
    print("N=1000, central: minimum 3 zeros with all positive levels retained and "
          "integer counts; zero is feasible with rational counts or a support subset.")


def check_or_build(build):
    requests = list(cases())
    f = endpoint_energies(max(n for n, *_ in requests), by_pairs=not build)
    saved = [] if build else json.loads(gzip.decompress(CERT.read_bytes()))
    if not build:
        assert len(requests) == len(saved)
    summaries = []
    for i, (n, window, step, retain) in enumerate(requests):
        actual = original_histogram(n, window, f)
        trades = find_trades(actual, step, retain) if build else saved[i]["trades"]
        row = replay(n, window, step, retain, actual, trades)
        if build:
            saved.append(dict(summary=row, trades=trades))
        else:
            assert row == saved[i]["summary"]
        summaries.append(row)
    if build:
        data = json.dumps(saved, separators=(",", ":")).encode()
        CERT.write_bytes(gzip.compress(data, compresslevel=9, mtime=0))
        with SUMMARY.open("w", newline="") as out:
            writer = csv.DictWriter(out, fieldnames=list(summaries[0]))
            writer.writeheader()
            writer.writerows(summaries)
    else:
        with SUMMARY.open(newline="") as saved_csv:
            assert list(csv.DictReader(saved_csv)) == [
                {key: str(value) for key, value in row.items()} for row in summaries
            ]
        completed = sum(row["remaining_zeros"] == 0 for row in summaries)
        print(f"Replayed {sum(row['records'] for row in summaries)} trade records. "
              f"All zeros removed in {completed}/{len(summaries)} cases.")
        check_small_integrality(f)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", action="store_true")
    if parser.parse_args().build:
        check_or_build(True)
    check_or_build(False)
