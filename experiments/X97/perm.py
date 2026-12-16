"""Exact labelled permutations, raw transcript search, and formula checks.

python3 -B perm.py            # recompute and compare
python3 -B perm.py --write    # regenerate perm.json
Only Python's standard library. Labels run from 0 to n-1.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, permutations
from math import comb, factorial
from pathlib import Path
import json
import sys


def cycle_type(s):
    unseen = set(range(len(s)))
    lengths = []
    while unseen:
        x = min(unseen)
        size = 0
        while x in unseen:
            unseen.remove(x)
            x = s[x]
            size += 1
        lengths.append(size)
    return tuple(sorted(lengths))


def falling(n, j):
    return factorial(n) // factorial(n-j)


def tv(a, b):
    p, q = sum(a.values()), sum(b.values())
    return Q(sum(abs(q*a[v] - p*b[v]) for v in a.keys() | b.keys()), 2*p*q)


def trace(s, d):
    x = 0
    out = []
    for _ in range(d):
        x = s[x]
        out.append(x)
    return tuple(out)


def fixed_profiles(n, retain=False):
    """Enumerate complete physical configurations, no cycle sampling."""
    max_d = n // 2
    fixed = [defaultdict(Counter) for _ in range(max_d+1)]
    chain = [defaultdict(Counter) for _ in range(max_d+1)]
    pools = defaultdict(list)
    for s in permutations(range(n)):
        cls = cycle_type(s)
        if retain:
            pools[cls].append(s)
        walk = trace(s, max_d)
        for d in range(max_d+1):
            fixed[d][cls][s[:d]] += 1
            chain[d][cls][walk[:d]] += 1
    first = Counter()
    examples = []
    for a, b in combinations(sorted(fixed[0]), 2):
        d = next(j for j in range(1, n+1) if a.count(j) != b.count(j))
        assert 2*d <= n
        if a.count(d) > b.count(d):
            a, b = b, a
        delta = b.count(d) - a.count(d)
        first[d] += 1
        assert tv(fixed[d-1][a], fixed[d-1][b]) == 0
        assert tv(chain[d-1][a], chain[d-1][b]) == 0
        fa, fb = fixed[d][a], fixed[d][b]
        na, nb = sum(fa.values()), sum(fb.values())
        fixed_adv = tv(fa, fb)
        chain_adv = tv(chain[d][a], chain[d][b])
        assert fixed_adv == Q((2**(d-1))*delta, comb(n, d))
        assert chain_adv == Q(d*delta, n)
        signed = Counter()
        for y in fa.keys() | fb.keys():
            r = sum(int(t >= d) for t in y)
            signed[r] += na*fb[y] - nb*fa[y]
        assert [Q(signed[r], na*nb) for r in range(d+1)] == [
            Q((-1)**r * delta * comb(d, r), comb(n, d)) for r in range(d+1)]
        if (n == 2*d and a == (2*d,)) or (a, b) in (
                ((1, 7), (1, 3, 4)), ((1, 1, 6), (1, 1, 2, 2, 2))):
            examples.append(dict(n=n, d=d, types=[a, b], counts=[na, nb],
                                 prefix_tv='0', fixed_tv=str(fixed_adv),
                                 feedback_tv=str(chain_adv),
                                 fixed_signed_mass_B_minus_A_by_r=[
                                     str(Q(signed[r], na*nb)) for r in range(d+1)]))
    return (dict(n=n, labelled=factorial(n), types=len(fixed[0]),
                 pairs=sum(first.values()), first_d=dict(sorted(first.items()))),
            examples, pools)


def raw_optimal(pool_a, pool_b, d):
    """Exact search over unrestricted query choices on complete histories.

    Each input configuration has equal mass within a pool. Repeating one in
    the pool is a way of representing an exact rational law. No formula for
    cycle counts, path states, or feedback is used in this search.
    """
    n = len(pool_a[0])
    n_a, n_b = len(pool_a), len(pool_b)
    positive = Counter()
    for ports in combinations(range(n), d):
        for pool, scale in ((pool_a, n_b), (pool_b, -n_a)):
            for s in pool:
                leaf = tuple((i, s[i]) for i in ports)
                positive[leaf] += scale

    def action(state, x):
        used_outputs = {y for _, y in state}
        return sum(best(tuple(sorted(state + ((x, y),))))
                   for y in range(n) if y not in used_outputs)

    @lru_cache(None)
    def best(state):
        if len(state) == d:
            return max(0, positive[state])
        used = {x for x, _ in state}
        return max(action(state, i) for i in range(n) if i not in used)

    forced = []
    for b in range(1, d+1):
        mass = sum(best(tuple(enumerate(y))) for y in permutations(range(n), b))
        forced.append(str(Q(mass, n_a*n_b)))
    assert Q(forced[0]) == Q(best(()), n_a*n_b)
    result = dict(first_batch_size_1_to_d=forced)
    if (n, d) == (8, 4):
        state = ((0, 3), (1, 4), (2, 5))
        counts = []
        for pool in (pool_a, pool_b):
            counts.append(sum(all(s[i] == y for i, y in state) for s in pool))
        assert counts[0]*n_b == counts[1]*n_a
        conditional = [str(Q(action(state, i), counts[0]*n_b))
                       for i in range(3, 8)]
        assert conditional == ['1/6']*3 + ['1/4']*2
        result['conditional'] = dict(history=state, matching_counts=counts,
                                     next_inputs=list(range(3, 8)),
                                     tv=conditional)
    best.cache_clear()
    return result


def path_values(n, d, delta):
    """Second solution of the control problem, using only open path counts."""
    v = {r: Q((r % 2)*d*delta, n*comb(n-d-1, r-1)) for r in range(1, d+1)}
    rows = []
    for t in range(d-1, 0, -1):
        m = n-t-1
        w = {}
        for r in range(1, t+1):
            end = ((r-1)*v.get(r-1, 0)+(m-r+1)*v[r])/m
            new = (r*v[r]+(m-r)*v[r+1])/m
            w[r] = max(end, new)
            rows.append(dict(t=t, r=r, extend=str(end), fresh=str(new)))
        v = w
    assert v[1] == Q(d*delta, n)
    return rows


def mixture(pools):
    # Uniform over this 6-element multiset vs uniform over the 6 transpositions.
    a = pools[(1, 1, 1, 1)]*3 + pools[(2, 2)]
    b = pools[(1, 1, 2)]
    assert len(a) == len(b) == 6
    stats = []
    for pool in (a, b):
        means = [str(Q(sum(cycle_type(s).count(j) for s in pool), len(pool)))
                 for j in range(1, 5)]
        f2 = sum(cycle_type(s).count(1)*(cycle_type(s).count(1)-1) for s in pool)
        stats.append(dict(mean_counts=means, fixed_point_factorial_2=str(Q(f2, len(pool)))))
    assert stats[0]['mean_counts'] == stats[1]['mean_counts']
    result = raw_optimal(a, b, 2)
    assert result['first_batch_size_1_to_d'] == ['5/6', '2/3']
    return dict(stats=stats, raw=result)


def solve():
    audit, examples, raw, four = [], [], {}, {}
    mixes = None
    for n in range(2, 10):
        row, selected, pools = fixed_profiles(n, retain=n in (4, 6, 8))
        audit.append(row)
        examples.extend(selected)
        if n in (4, 6, 8):
            d = n//2
            a, b = pools[(n,)], pools[(d, d)]
            solve_raw = raw_optimal(a, b, d)
            forced = solve_raw['first_batch_size_1_to_d']
            assert forced[0] == '1'
            assert Q(forced[-1]) == Q(2**d, comb(n, d))
            raw[d] = dict(raw=solve_raw, path_values=path_values(n, d, 2))
            if n == 4:
                four = dict(single_four_cycle=a, two_transpositions=b,
                            reset_return_two_steps='1/3')
                for pool in (a, b):
                    mass = sum(t[s[0]] == 0 for s in pool for t in pool)
                    assert Q(mass, len(pool)**2) == Q(1, 3)
                mixes = mixture(pools)
    return dict(label_origin=0, audit=audit, examples=examples, four_ports=four,
                exact_control=raw, equal_mean_cycle_mixture=mixes,
                labelled_total=sum(row['labelled'] for row in audit),
                class_pairs_total=sum(row['pairs'] for row in audit))


if __name__ == '__main__':
    if sys.argv[1:] not in ([], ['--write']):
        raise SystemExit('usage: python3 -B perm.py [--write]')
    data = solve()
    payload = json.dumps(data, ensure_ascii=False, indent=2) + '\n'
    path = Path(__file__).with_name('perm.json')
    if sys.argv[1:]:
        path.write_text(payload)
    assert path.read_text() == payload
    print('perm OK', data['labelled_total'], data['class_pairs_total'],
          {d: record['raw']['first_batch_size_1_to_d']
           for d, record in data['exact_control'].items()})
