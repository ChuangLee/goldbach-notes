"""Exact small-window certificates for valuation marginals in a progression."""
import argparse
import itertools
import json
import math
from collections import Counter, defaultdict


def primes(b):
    return [p for p in range(2, b + 1)
            if all(p % i for i in range(2, math.isqrt(p) + 1))]


def subsets(s, t):
    for k in range(min(len(s), t) + 1):
        yield from itertools.combinations(s, k)


def signature(n, observable):
    out = []
    for p in observable:
        if p > n:
            break
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        if e:
            out.append((p, e))
    return tuple(out), n


def window(x, b, q, a, channel, length=None):
    assert x > b > 1 and q >= 1 and math.gcd(a, q) == 1
    length = length or x
    band = tuple(p for p in primes(b) if p * p > b)
    visible = band if channel == 'band' else tuple(primes(b))
    # Only classes whose visible valuations all lie in {0,1} can change.
    slots, target = defaultdict(list), {}
    inputs = range(x + ((a - x) % q), x + length, q)
    for n in inputs:
        word, residual = signature(n, visible)
        if any(e != 1 or p not in band for p, e in word):
            continue
        support = tuple(p for p, _ in word)
        if residual == 1:
            target[n] = support
        else:
            slots[support].append(n)
    assert target
    return inputs, band, visible, slots, target


def first_forced(inputs, band, visible, target):
    # A monomial on the chosen subset of positive divisibility bits.
    # It forces D as soon as every multiple in this actual AP lies in D.
    first = next(iter(inputs))
    q = inputs.step
    for t in range(1, len(band) + 1):
        for n, word in sorted(target.items()):
            for s in itertools.combinations(word, t):
                d = math.prod(s)
                assert math.gcd(q, d) == 1
                r = (-first * pow(q, -1, d)) % d
                hits = list(inputs[r::d])
                if hits and all(v in target for v in hits):
                    return dict(t=t, subset=s, d=d, hits=hits)
    raise AssertionError("single-window certificate missing")


def transport(inputs, band, visible, slots, target, t):
    need = Counter()
    assert all(len(word) > t for word in target.values())
    for word in target.values():
        for s in subsets(word, t):
            j = t - len(s)
            need[s] += (-1)**j * math.comb(len(word) - len(s) - 1, j)
    delta = Counter({n: -1 for n in target})
    for s, count in sorted(need.items()):
        supplied = slots.get(s, [])
        if (count < 0 and -count > len(supplied)) or (count > 0 and not supplied):
            return dict(t=t, status="insufficient_anchors", subset=s,
                        signed_demand=count, available=len(supplied))
        for i in range(abs(count)):
            # A positive correction may reuse an anchor on small inputs.
            delta[supplied[i % len(supplied)]] += 1 if count > 0 else -1
    assert all(n in inputs and 1 + d >= 0 for n, d in delta.items())
    assert all(delta[n] == -1 for n in target)
    assert sum(delta.values()) == 0
    # Independent check from the final integers, using exact valuations.
    # Every nonzero delta has a 0/1 signature. Moment equality for positive
    # subsets implies every assignment (also zero queries) by inversion.
    moments = Counter()
    for n, amount in delta.items():
        word, residual = signature(n, visible)
        assert all(e == 1 and p in band for p, e in word)
        assert (residual == 1) == (n in target)
        for part in subsets(word, t):
            moments[part] += amount
    assert all(c == 0 for c in moments.values())
    # Enumerate all transcripts for every maximal query set on modified rows.
    # Equality for smaller query sets follows by marginalization.
    words = {n: dict(signature(n, visible)[0]) for n in delta}
    transcript_cells = 0
    for test in itertools.combinations(visible, t):
        amounts = Counter()
        for n, d in delta.items():
            amounts[tuple(words[n].get(p, 0) for p in test)] += d
        assert all(d == 0 for d in amounts.values())
        transcript_cells += len(amounts)
    return dict(t=t, status="matched", query_sets=math.comb(len(visible), t),
                changed_cells_checked=transcript_cells,
                discrepancy=0, target_before=len(target), target_after=0,
                changed_integers=len(delta), max_weight=1 + max(delta.values()),
                weights_delta=sorted(delta.items()))


def run(case):
    inputs, band, visible, slots, target = args = window(**case)
    forced = first_forced(inputs, band, visible, target)
    levels = []
    for t in range(0, forced['t']):
        level = transport(*args, t)
        levels.append(level)
    # Reweightings at each passing level are separate experiments.
    return dict(parameters=case, size=len(inputs), band=band, visible=visible,
                target=sorted(target), first_forcing_positive_monomial=forced,
                levels=levels)


CASES = [
    dict(x=30000, b=31, q=1, a=0, channel='band'),
    dict(x=30000, b=31, q=1, a=0, channel='all'),
    dict(x=524288, b=43, q=13, a=5, channel='band'),
    dict(x=524288, b=43, q=13, a=5, channel='all'),
    dict(x=890000, b=67, q=17, a=3, channel='all', length=173000),
]

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--case', type=json.loads,
                   help='replace the default cases with one JSON object')
    p.add_argument('--summary', action='store_true')
    args = p.parse_args()
    rows = [run(c) for c in ([args.case] if args.case else CASES)]
    if args.summary:
        for r in rows:
            print(r['parameters'], r['size'], len(r['target']),
                  [(v['t'], v['status'], v.get('max_weight')) for v in r['levels']],
                  r['first_forcing_positive_monomial'])
    else:
        print(json.dumps(rows, sort_keys=True, ensure_ascii=False,
                         separators=(',', ':')))
