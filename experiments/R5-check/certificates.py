"""Rebuild the divisor data, then read the archived trades only as witnesses."""
from array import array
from bisect import bisect_right
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import gzip
import hashlib
import json
from math import isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
EXPERIMENTS = HERE.parent


def proper_divisor_sums(limit):
    smallest = array("i", [0]) * (limit + 1)
    for p in range(2, isqrt(limit) + 1):
        if smallest[p] == 0:
            for n in range(p * p, limit + 1, p):
                if smallest[n] == 0:
                    smallest[n] = p
    sigma = array("i", [0, 1]) + array("i", [0]) * (limit - 1)
    core = array("i", [0, 1]) + array("i", [0]) * (limit - 1)
    for n in range(2, limit + 1):
        p = smallest[n] or n
        q = n // p
        core[n] = q if q % p else core[q]
        sigma[n] = p * sigma[q] + sigma[core[n]]
    return array("i", (sigma[n] - n - 1 for n in range(limit + 1)))


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def half_window(n, name):
    start = max(3, (n + 2) // 3) if name == "central" else 3
    return range(start | 1, n // 2, 2)


def moments(hist, through=3):
    return [sum(count * level**j for level, count in hist.items())
            for j in range(through + 1)]


def single_ends_and_composite_edges(f, n, name):
    half = half_window(n, name)
    endpoints = range(half.start, n-half.start+1, 2)
    z = sum(f[a] == 0 for a in endpoints if 2*a != n)
    cc = sum(f[a] > 0 and f[n-a] > 0 for a in half)
    return dict(slots=len(half), prime_ends=z, composite_edges=cc, inferred_pairs=z-len(half)+cc)


def small_certificates(f):
    n = 98
    ends = [a for a in range(3, n - 1, 2) if 2 * a != n]
    z = sum(f[a] == 0 for a in ends)
    positives = sorted(f[a] for a in ends if f[a] > 0)
    diff = sum((f[a] - f[n-a])**2 for a in ends) // 2
    threshold = sum(y*y for y in positives[:z])
    assert (len(ends), z, diff, threshold) == (46, 23, 11667, 13491)
    central = [a for a in ends if (n + 2) // 3 <= a <= 2 * n // 3]
    prime_ends = [a for a in central if prime(a)]
    cc = [[a, n-a] for a in half_window(n, "central")
          if f[a] > 0 and f[n-a] > 0]
    t7 = json.loads((EXPERIMENTS / "T7-duality/certificate-98-C8.json").read_text())
    retained = [a for a in prime_ends if t7["weight_numerators"].get(str(a), 0) > 0]
    assert (len(central), len(prime_ends), cc, len(retained)) == (16, 7, [[33, 65], [35, 63]], 6)
    counts = single_ends_and_composite_edges(f, n, "central")
    assert counts["inferred_pairs"] == len(prime_ends) - len(central) // 2 + len(cc) == 1
    assert t7["Q"] == 12 and t7["weight_numerators"].get("1", 0) == 0 and 61 not in retained
    c98 = dict(endpoints=len(ends), zero_endpoints=z, D=diff, T_z=threshold,
               central_prime_ends=prime_ends, two_composite_edges=cc, T7_retained=retained,
               separate_count=counts)

    n = 1000
    hist = Counter(f[a] + f[n-a] for a in half_window(n, "central"))
    odd = {k: v for k, v in hist.items() if k % 2}
    allowed = sorted(k // 2 for k in hist if k and k % 2 == 0)
    half = Counter({k // 2: v for k, v in hist.items() if k % 2 == 0})
    for k in allowed:
        half[k] -= 1
    count, target, square = moments(half, 2)
    assert (count, target, square) == (16, 648, 79124)

    # Descending enumeration of multisets. For remaining entries in [0,b],
    # their square sum t satisfies s^2/j <= t <= b*s.
    base = allowed[0]
    increments = [k - base for k in allowed]

    @lru_cache(maxsize=None)
    def find(slots, total, squares, last):
        if not slots or not total:
            return (0,) * slots if total == squares == 0 else None
        if total * total > slots * squares or increments[last] * total < squares:
            return None
        lower = (squares + total - 1) // total
        upper = min(total, isqrt(squares), increments[last])
        for i in range(bisect_right(increments, upper) - 1, -1, -1):
            v = increments[i]
            if v < lower:
                break
            rest = find(slots - 1, total-v, squares-v*v, i)
            if rest is not None:
                return (v,) + rest
        return None

    feasibility = []
    for zeros in range(4):
        k = count - zeros
        result = find(k, target-base*k, square-2*base*target+base*base*k, len(allowed)-1)
        feasibility.append(result is not None)
    assert feasibility == [False, False, False, True]
    witness = Counter({21: 5, 27: 5, 65: 1, 100: 1, 243: 1, 0: 3})
    rational = {21: Fraction(30677, 2556), 57: Fraction(7411, 2232),
                305: Fraction(11933, 17608)}
    deletions = {21: 9, 24: 1, 27: 1, 33: 1, 58: 29, 72: 1,
                 85: 1, 119: 1, 180: 31, 297: 1, 305: 3}
    assert moments(witness, 2) == moments(rational, 2) == [count, target, square]
    assert moments(deletions, 2) == [79, 9023, 1502173]
    assert set(witness) - {0} <= set(allowed) and set(rational) | set(deletions) <= set(allowed)
    assert hist[0] == 9 and moments(hist, 2) == [83, 19302, 6429840]
    assert odd == {183: 1, 315: 1, 355: 1, 403: 1} and len(allowed) == 63
    c1000 = dict(moments=moments(hist, 2), odd=odd, allowed_half_levels=allowed,
                 residual=[count, target, square], feasible_z_0_to_3=feasibility,
                 reachable_witness=witness, actual_zeros=hist[0])
    return c98, c1000


def positive_layer(f, n, name, k):
    a = (n+2)//3
    if name == "central":
        # Concavity gives the minimum of sqrt(t) + sqrt(n-t) at an endpoint.
        assert isqrt(a) + isqrt(n-a) > k
    else:
        assert n > k*k
    lo, hi = (a, n-a) if name == "central" else (3, n-3)
    candidates = [m for m in range(lo | 1, min(hi, k*k)+1, 2)
                  if 2*m != n and f[m] == k]
    verified = [m for m in candidates if prime(n-m)]
    return candidates, verified


def replay(f, source):
    outputs = {}
    summary = []
    with gzip.open(source, "rt") as fil:
        records = json.load(fil)
    for entry in records:
        meta, trades = entry["summary"], entry["trades"]
        n, name, step = meta["N"], meta["window"], meta["step"]
        half = half_window(n, name)
        history = Counter(f[a] + f[n-a] for a in half)
        original = history.copy()
        # A second evaluation of the cubic moment uses one-end cubes and
        # products vanishing unless both ends are composite.
        cubic = sum(f[a]**3 + f[n-a]**3 + 3*f[a]*f[n-a]*(f[a]+f[n-a]) for a in half)
        total_change = 0
        for x, y, copies in trades:
            assert min(x, y, copies) > 0 and x % step == y % step == 0
            remove = Counter([0, 2*x+y, x+2*y])
            add = Counter([x, y, 2*x+2*y])
            assert moments(remove, 2) == moments(add, 2)
            assert all(original[v] > 0 for v in add.keys() | remove.keys())
            for level, multiplicity in remove.items():
                history[level] -= multiplicity * copies
                assert history[level] >= (meta["reserve_one"] if level else 0)
            for level, multiplicity in add.items():
                history[level] += multiplicity * copies
            total_change += copies * 6*x*y*(x+y)
        before, after = moments(original), moments(history)
        assert before[:3] == after[:3] and before[3] == cubic
        assert after[3] - before[3] == total_change > 0
        assert history[0] == meta["remaining_zeros"]
        assert sum(history[k] == 0 for k in original if k) == meta["lost_positive_levels"]
        assert all(history[k] == original[k] for k in original if k % step)
        for r in range(step):
            assert sum(v for k, v in history.items() if k % step == r) == sum(
                v for k, v in original.items() if k % step == r)
        digest = hashlib.sha256(json.dumps(trades, separators=(",", ":")).encode()).hexdigest()
        assert digest == meta["trades_sha256"] and len(trades) == meta["records"]
        assert original[0] == meta["initial_zeros"] == history[0] + sum(m for _, _, m in trades)
        assert before[:3] == [meta[key] for key in ("mass", "first", "second")]
        summary.append(dict(N=n, window=name, step=step, records=len(trades), final_zeros=history[0],
                            lost_levels=meta["lost_positive_levels"]))
        if n != 10**6 or step != 12:
            continue
        assert history[0] == 0 and meta["reserve_one"] == 1
        first_change = {"full": 60, "central": 1164}[name]
        # The true value can be evaluated before seeing either histogram.
        candidates, verified = positive_layer(f, n, name, first_change)
        assert first_change == min(k for k in original if k and original[k] != history[k])
        assert len(verified) == original[first_change]
        counts = single_ends_and_composite_edges(f, n, name)
        assert counts["inferred_pairs"] == original[0]
        outputs[name] = dict(trade_sha256=digest, records=len(trades), before=before, after=after,
                             separate_count=counts,
                             zeros=[original[0], history[0]], cubic_increase=total_change,
                             positive_levels=len(original)-1, level=first_change,
                             true_level_count=len(verified), traded_level_count=history[first_change],
                             composite_candidates=candidates, prime_complement_for=verified)
    assert set(outputs) == {"central", "full"}
    assert len(summary) == 22 and sum(row["final_zeros"] == 0 for row in summary) == 21
    return outputs, summary


if __name__ == "__main__":
    sums = proper_divisor_sums(10**6)
    cert98, cert1000 = small_certificates(sums)
    large, replayed = replay(sums, EXPERIMENTS / "T14-exact/integer-trades.json.gz")
    small = single_ends_and_composite_edges(sums, 12, "full")
    assert small == dict(slots=2, prime_ends=3, composite_edges=0, inferred_pairs=1)
    result = {"12": small, "98": cert98, "1000": cert1000, "1000000": large, "all_replays": replayed}
    (HERE / "certificates.json").write_text(json.dumps(result, indent=2) + "\n")
