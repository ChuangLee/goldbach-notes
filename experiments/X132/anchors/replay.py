"""Finite witness replay for MOVING.md, ROOT.md and SPLIT.md. Standard library."""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations
from math import isqrt
from pathlib import Path
import json

LIMIT = 2_000_000
CASES = (
    ("swap", (5, 7, 17, 37)),
    ("transfer", (5, 7, 19, 43)),
    ("without_ramsey", (5, 11, 23, 47)),
)


def primes_through(n):
    v = bytearray([1]) * (n + 1)
    v[0:2] = bytes(2)
    for i in range(2, isqrt(n) + 1):
        if v[i]:
            v[i * i::i] = bytes((n - i * i) // i + 1)
    return v


def find_columns(p, primes, extent):
    """First exact window for each mask, in increasing order of the prime Q0."""
    offsets = tuple(v - p[0] for v in p[1:])
    zeros = [j for j in range(2, extent + 1, 2) if j not in offsets]
    found = {}
    for q in range(10001, LIMIT, 2):
        if not primes[q] or any(primes[q + x] for x in zeros):
            continue
        mask = "".join(str(primes[q + x]) for x in offsets)
        found.setdefault(mask, q)
        if len(found) == 2 ** len(offsets):
            return found
    raise ValueError(f"unrealized masks for {p}, found {found}")


def test_case(name, p, prime):
    assert all(prime[t] for t in p)
    lower = [None] + [min(t // 2, t - p[i - 1]) for i, t in enumerate(p) if i]
    upper = [None] + [t + 4 for t in p[1:]]
    extent = p[-2] - p[0] + upper[-1]
    triple = {(k, l, i): prime[p[i] + p[k] - p[l]]
              for k, l, i in combinations(range(len(p)), 3)}
    types = sorted(set(triple.values()))
    assert types == {"swap": [0], "transfer": [1], "without_ramsey": [0, 1]}[name]
    found = find_columns(p, prime, extent)
    data = {}
    control = dict(missing_color=[0, 0], mask_rotation=[0, 0], full_recode=[0, 0])
    fixed_lower = None
    tests = dict(windows=0, shifts=0, even_shifts=0, ranks=0, swaps=0)
    for mask, q in sorted(found.items()):
        n = q - p[0]
        active = (1,) + tuple(map(int, mask))
        permuted = (1,) + active[2:] + active[1:2]
        Q = [n + t for t in p]
        assert [prime[x] for x in Q] == list(active)
        middle, ranks = {}, []
        for i in range(1, len(p)):
            for k in range(i):
                y = Q[k]
                L, U = lower[i], upper[i]
                lo, hi = y + L, y + U
                hits = [v for v in range(lo, hi + 1) if prime[v]]
                assert hits == ([Q[i]] if active[i] else [])
                tests["windows"] += 1
                too_wide = [v for v in range(y + 2, hi + 1) if prime[v]]
                if fixed_lower is None and hits != too_wide and active[k]:
                    fixed_lower = dict(mask=mask, i=i, k=k, Qk=y, window=[L, U],
                                       correct=hits, start_at_two=too_wide)
                for d in range(L, U + 1):
                    N = y + d
                    small = [s for s in range(2, d - L + 1) if prime[s] and prime[N - s]]
                    cand = d - p[i] + p[k]
                    eligible = cand >= 2 and prime[cand]
                    assert small == ([cand] if active[i] and eligible else [])
                    tests["shifts"] += 1
                    if N % 2 == 0:
                        tests["even_shifts"] += 1
                        if N not in middle:
                            middle[N] = sum(prime[s] and prime[N - s]
                                            for s in range((N + 7) // 8, N // 6 + 1))
                            assert middle[N] > 0
                    raw = sorted(N - h for h in hits if N - h >= 2 and prime[N - h])
                    rotated = [cand] if permuted[i] and eligible else []
                    for key, guess in [("mask_rotation", rotated), ("full_recode", raw)]:
                        control[key][0] += small != guess
                        control[key][1] += 1
                if not active[k]:
                    continue
                N = p[i] + y
                before = [s for s in range(2, p[i]) if prime[s] and prime[N - s]]
                direct = [p[k]] if active[i] else []
                extra = [p[i] + p[k] - p[l] for l in range(k + 1, i)
                         if active[l] and triple[k, l, i]]
                assert before == sorted(direct + extra)
                tests["ranks"] += 1
                control["missing_color"][0] += before != direct
                control["missing_color"][1] += 1
                if active[i]:
                    assert p[k] + Q[i] == N and prime[Q[i]] and p[k] == min(before)
                    tests["swaps"] += 1
                ranks.append([i, k, N, before, middle[N]])
        data[mask] = dict(n=n, Q=Q, ranks=ranks,
                          distinct_even_targets=len(middle),
                          minimum_middle_count=min(middle.values()),
                          middle_checksum=sum(k * v for k, v in middle.items()))
    assert fixed_lower
    assert control["full_recode"][0] == 0
    return dict(p=p, L=lower, U=upper,
                triple=[[k, l, i, v] for (k, l, i), v in triple.items()],
                candidates=data, tests=tests, first_fixed_lower_failure=fixed_lower,
                errors_over_total=control)


def variational():
    """Conservative step-function witness. Exact fractions before smoothing."""
    T = Fraction(11, 25)
    theta = Fraction(9, 10)
    assert 2 * T < theta
    grid = []
    for cells in (32, 64):
        w = T / cells
        f = [1 / (1 - 2 * T + 2 * i * w) for i in range(1, cells)]
        whole = w * sum(x * x for x in f)
        root = (w * sum(f)) ** 2
        block = w * sum(x * x * (T - (i + 1) * w) for i, x in enumerate(f))
        global_charge = w * whole
        margin = root + 2 * block - whole
        assert (margin > 0) == (cells == 64)
        assert root + 2 * global_charge < whole
        grid.append(dict(cells=cells, whole=float(whole), root=float(root), block=float(block),
                         shared_support_margin=float(root + 2 * global_charge - whole),
                         sliced_margin=float(margin), exact=str(margin)))
    return dict(theta=str(theta), T=str(T), tests=grid)


def splitting_controls():
    """Remove one premise in SPLIT at a time. Bits are synthetic, not prime labels."""
    result = []
    for r in (3, 5, 8):
        q = 2 ** r
        total = q * q
        a = {x for x in range(total) if x // q == 0 and x != 0}
        b = {x for x in range(total) if x // q == 0 and x != 1}
        assert len(a & b) == q - 2
        result.append(dict(r=r, n=total, single=len(a) / total,
                           pair_over_nominal_square=len(a & b),
                           hits_with_repeated_prefix=q - 1, hits_plain_prefix=1))
    return result


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true", help="compare with stored result")
    args = parser.parse_args()
    prime = primes_through(LIMIT + 200)
    report = dict(search_start_Q0=10001, search_limit_exclusive=LIMIT,
                  rank_fields=["i", "k", "N", "earlier_primes", "middle_count"],
                  middle_range=["ceil(N/8)", "floor(N/6)"],
                  prime_windows={name: test_case(name, p, prime) for name, p in CASES},
                  root_variational=variational(), synthetic=splitting_controls())
    payload = json.dumps(report, ensure_ascii=False, sort_keys=True, indent=2) + "\n"
    target = Path(__file__).with_name("replay.json")
    if args.check:
        assert payload == target.read_text()
    else:
        target.write_text(payload)
    print(json.dumps({k: [v["tests"], v["errors_over_total"], v["first_fixed_lower_failure"]]
                      for k, v in report["prime_windows"].items()}, ensure_ascii=False))


if __name__ == "__main__":
    main()
