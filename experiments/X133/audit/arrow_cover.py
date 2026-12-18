"""Finite certificates for X133. Run from the repository root with Python 3."""
import json
from itertools import combinations
from math import isqrt, prod


def odd_primes(bound):
    return [p for p in range(3, bound + 1, 2)
            if all(p % d for d in range(3, isqrt(p) + 1, 2))]


def fixed_table(bound, marks, width_two=False):
    """Row -> oriented labels. Choice precedes both targets."""
    primes = set(odd_primes(bound))
    table, used = {}, set()
    for s in range(6, bound + 1, 2):
        tags = [p for p in marks if s - p in primes]
        if not width_two:
            if tags:
                table[s] = tuple(tags)
            continue
        tags.sort(key=lambda p: (2 * p != s, p))
        for p, r in combinations(tags, 2):
            a, b = sorted((p, r))
            key = (a, b, s % a, s % b)
            if a + b != s and key not in used:
                used.add(key)
                table[s] = (a, b)
                break
        else:
            if s // 2 in tags:
                table[s] = (s // 2,)
    return table


def forbidden_pairs(table, marks):
    """Independent check using only forbidden pairs of residues."""
    edges = {(p, s % p, r, s % r)
             for s, labels in table.items() for p in labels for r in labels}
    live = [((), ())]
    for p in marks:
        out = []
        for u, v in live:
            for a in range(p):
                if any((p, a, r, b) in edges for r, b in v):
                    continue
                left = u + ((p, a),)
                for b in range(p):
                    if all((r, c, p, b) not in edges for r, c in left):
                        out.append((left, v + ((p, b),)))
        live = out
        yield len(live)


def certify(table, marks):
    """Retain ordered pairs of residue prefixes having no common row."""
    masks = {p: [0] * p for p in marks}
    for i, (s, tags) in enumerate(table.items()):
        for p in tags:
            masks[p][s % p] |= 1 << i
    live = [(0, 0)]
    profile = []
    for p in marks:
        live = [(u | a, v | b) for u, v in live
                for a in masks[p] if not a & v
                for b in masks[p] if not b & (u | a)]
        profile.append(len(live))
    assert not live and profile == list(forbidden_pairs(table, marks))
    return {'marks': marks, 'rows': len(table), 'labels': sum(map(len, table.values())),
            'width': max(map(len, table.values())), 'uncovered': profile}


def triple(bound, start):
    """All marks. Check the same sets by factor-divisibility and by q,p directly."""
    primes = set(odd_primes(bound))
    all_rows = fixed_table(bound, sorted(primes))
    ns = [start + i for i in (0, 2, 4)]
    period = 2 * prod(p for p in primes if p <= bound - 3)
    sets = []
    for n in ns:
        assert n > bound
        rows = {s for s, tags in all_rows.items() if any((n-s) % p == 0 for p in tags)}
        for target in [n, n + period]:
            assert rows == {q+p for q in primes for p in primes
                            if q+p <= bound and (target-q) % p == 0}
        sets.append(rows)
    pairs = [sorted(sets[i] & sets[j]) for i, j in combinations(range(3), 2)]
    assert all(pairs) and not set.intersection(*sets)
    return {'targets': ns, 'period': period, 'sizes': list(map(len, sets)),
            'pair_sizes_01_02_12': list(map(len, pairs)), 'pair_rows_01_02_12': pairs,
            'triple_rows': []}


def main():
    m6, m9 = odd_primes(17), odd_primes(29)
    short = fixed_table(466, m6)
    narrow = fixed_table(20000, m9, True)
    primes = set(odd_primes(20000))
    for s, tags in narrow.items():
        assert len(tags) <= 2 and len({min(p, s-p) for p in tags}) == len(tags)
        assert all(p in primes and s-p in primes for p in tags)
    report = {'short_466': certify(short, m6), 'width_two_20000': certify(narrow, m9),
              'all_marks_466': triple(466, 845066)}
    print(json.dumps(report, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    main()
