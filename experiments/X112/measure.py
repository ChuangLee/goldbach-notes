"""A finite test of what survives compression to a fixed additive score.

python3 -B experiments/X112/measure.py
python3 -B experiments/X112/measure.py 84016 91138
Use --weights score.json on arbitrary disjoint pairs with JSON keys
pairs (two weights per pair), lower (required total score).
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import json
from math import gcd, isqrt
from pathlib import Path


def frontier(pairs, lower):
    """Exact min number of simultaneous hits at a required score, for binary data.

    Leave every negative position empty. A conflict costs the smaller positive
    weight. Start with a best conflict-free table and buy largest gains first.
    """
    free, both, price = 0, 0, []
    for a, b in pairs:
        x, y = sorted((max(0, a), max(0, b)))
        free += y
        both += x + y
        if x:
            price.append(x)
    current = free
    k = 0
    for gain in sorted(price, reverse=True):
        if current >= lower:
            break
        current += gain
        k += 1
    return dict(free=free, unrestricted=both, lower=lower,
                min_pairs=k if current >= lower else None,
                price_histogram=sorted(Counter(price).items()))


def arithmetic(top):
    spf = list(range(top + 1))
    for p in range(2, isqrt(top) + 1):
        if spf[p] == p:
            for j in range(p * p, top + 1, p):
                if spf[j] == j:
                    spf[j] = p
    return spf


def reflection(n, spf, modulus=30):
    if n < 400 or n % 2:
        raise ValueError("expected an even centre >= 400")
    left = range((n + 2) // 3, n // 2)
    points = tuple(v for x in left for v in (x, n - x))
    prime = {x for x in points if spf[x] == x}
    old = Counter(x % modulus for x in prime)
    s0 = sum(m for r, m in old.items() if gcd(n - r, modulus) == 1)
    # All queries below use only the modulus, ordinary divisibility, and s0.
    stages = []
    for num in (1, 3, 5, 6):
        y = isqrt(n * num * num // 64)
        small = [p for p in range(2, y + 1) if spf[p] == p]

        def val(x):
            return int(gcd(n - x, modulus) == 1) - 2 * sum(x % p == 0 for p in small)

        raw = ((val(x), val(n - x)) for x in left)
        test = frontier(raw, s0)
        double = sum(spf[x] > y and spf[n - x] > y for x in left)
        assert double == test['unrestricted'] - test['free']
        assert test['min_pairs'] is not None
        test.update(y=y, prime_divisors=len(small), dual_pairs=double)
        stages.append(test)

    # Audit only. Make a binary alternative with no true or synthetic pair.
    swap = {x for x in prime if n - x in prime}
    available = defaultdict(list)
    for x in points:
        if x not in prime and n - x not in prime:
            available[x % modulus].append(x)
    fresh = set()
    moves = []
    for x in sorted(swap):
        pool = available[x % modulus]
        while pool and n - pool[-1] in fresh:
            pool.pop()
        if not pool:
            raise ValueError(f"insufficient replacements, centre {n}, class {x % modulus}")
        y = pool.pop()
        fresh.add(y)
        if len(moves) < 3:
            moves.append([x, y, spf[y]])
    fake = prime.difference(swap) | fresh
    assert Counter(x % modulus for x in fake) == old
    assert all(n - x not in fake and n - x not in prime for x in fake)
    assert all(s['min_pairs'] <= len(swap) // 2 for s in stages)
    count = Counter()
    for x in fresh:
        u = x
        while u > 1:
            p = spf[u]
            count[p] += 1
            while u % p == 0:
                u //= p
    scores = [s0 - 2 * sum(k for p, k in count.items() if p <= s['y'])
              for s in stages]
    assert all(s <= entry['free'] for s, entry in zip(scores, stages))
    return dict(n=n, modulus=modulus, residue_counts=sorted(old.items()),
                tests=stages, audit=dict(true_pairs=len(swap) // 2, fake_pairs=0,
                fake_with_true=0, swaps=len(fresh), examples=moves, fake_scores=scores,
                first_divisor=min(count, default=None)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--weights', type=Path)
    ap.add_argument('n', nargs='*', type=int)
    args = ap.parse_args()
    if args.weights:
        data = json.loads(args.weights.read_text())
        out = frontier(data['pairs'], data['lower'])
    else:
        initial = [60060, 65536, 77770]
        holdout = [89022, 100004, 123456, 200026]
        spf = arithmetic(max(args.n or initial + holdout))
        group = lambda ns: [reflection(n, spf) for n in ns]
        out = (dict(new=group(args.n)) if args.n else
               dict(initial=group(initial), holdout=group(holdout)))
    print(json.dumps(out, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    main()
