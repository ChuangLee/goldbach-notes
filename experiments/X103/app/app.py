"""Endpoint marginals on a reflected interval. Python 3.9+, standard library."""
from collections import Counter, defaultdict, deque
from math import gcd, isqrt
from pathlib import Path
import json
import sys

ROOT = Path(__file__).resolve().parent
SRC, DST = (0, 0), (1, 0)
CASES = (6000, 58120)
HOLD = range(65536, 67584, 2)


def sieve(n):
    f = [0] * (n + 1)
    for p in range(2, isqrt(n) + 1):
        if f[p]:
            continue
        for j in range(p * p, n + 1, p):
            if not f[j]:
                f[j] = p
    return f


def threshold(n):
    return isqrt(isqrt(81 * n // 256))


def rows(n, f):
    z = threshold(n)
    return [(x, f[x], f[n-x]) for x in range(n // 3 + 1, n // 2)
            if x % 2 and gcd(x, n) == 1 and (not f[x] or f[x] > z)
            and (not f[n-x] or f[n-x] > z)]


def recode(table, mode):
    return [(x, i if mode in ('left', 'full') else int(bool(i)),
             j if mode in ('right', 'full') else int(bool(j))) for x, i, j in table]


def histogram(table, weights=None):
    ct = Counter()
    for x, i, j in table:
        ct[i, j] += 1 if weights is None else weights[x]
    return ct


def margins(ct):
    left, right = Counter(), Counter()
    for (i, j), c in ct.items():
        left[i] += c
        right[j] += c
    return left, right


def solve(ct, upper=2, limit=None):
    """Dinic. Omit the target cell. A signed change on row e is in [-1,upper-1]."""
    caps = defaultdict(Counter)
    for (i, j), c in ct.items():
        if i or j:
            a, b = (0, i), (1, j)
            caps[a][b] += (upper - 1) * c
            caps[b][a] += c
    value = 0
    while True:
        levels, queue = {SRC: 0}, deque([SRC])
        while queue:
            a = queue.popleft()
            for b, c in caps[a].items():
                if c > 0 and b not in levels:
                    levels[b] = levels[a] + 1
                    queue.append(b)
        if DST not in levels or value == limit:
            flow = {(i, j): (upper - 1)*c - caps[(0, i)][(1, j)]
                    for (i, j), c in ct.items() if i or j}
            flow[0, 0] = -value
            return value, set(levels), flow
        nxt, cur = {a: iter(tuple(caps[a])) for a in levels}, {}

        def send(a, cap):
            if a == DST:
                return cap
            while True:
                if a not in cur:
                    try:
                        cur[a] = next(nxt[a])
                    except StopIteration:
                        return 0
                b = cur[a]
                if levels.get(b, 0) == levels[a] + 1 and caps[a][b] > 0:
                    add = send(b, min(cap, caps[a][b]))
                    if add > 0:
                        caps[a][b] -= add
                        caps[b][a] += add
                        return add
                del cur[a]

        while value != limit:
            add = send(SRC, 10**9 if limit is None else limit - value)
            if not add:
                break
            value += add


def cut(ct, shore):
    assert SRC in shore and DST not in shore
    pos = neg = 0
    for (i, j), c in ct.items():
        if i or j:
            a, b = (0, i) in shore, (1, j) in shore
            pos += c * (a and not b)
            neg += c * (b and not a)
    return pos, neg


def coded(ct, shore):
    return sum(c * (((0, i) in shore) - ((1, j) in shore))
               for (i, j), c in ct.items())


def witness(table, upper=2):
    ct = histogram(table)
    g = ct[0, 0]
    lam, shore, change = solve(ct, upper)
    a, b = cut(ct, shore)
    assert (upper - 1)*a + b == lam
    if lam > g:
        change = solve(ct, upper, g)[2]
    w = {}
    for x, i, j in table:
        delta = min(upper - 1, max(-1, change[i, j]))
        w[x] = 1 + delta
        change[i, j] -= delta
    assert not any(change.values())
    new = histogram(table, w)
    assert margins(ct) == margins(new)
    assert coded(ct, shore) == coded(new, shore)
    assert new[0, 0] == max(0, g - lam)
    assert coded(ct, shore) == g + a - b
    return {
        'upper': upper, 'lambda': lam, 'guaranteed': new[0, 0],
        'left_in': sorted(i for side, i in shore if side == 0),
        'right_in': sorted(i for side, i in shore if side == 1),
        'a': a, 'b': b, 'Z': coded(ct, shore),
        'weights_except_1': [[x, v] for x, v in w.items() if v != 1]
    }


def one_sides(ct):
    pp = ct[0, 0]
    left, right = margins(ct)
    pc, cp = left[0]-pp, right[0]-pp
    cc = sum(ct.values())-pp-pc-cp
    lval = sum(min(ct[i, 0], n-ct[i, 0]) for i, n in left.items() if i)
    rval = sum(min(ct[0, j], n-ct[0, j]) for j, n in right.items() if j)
    return [pp, pc, cp, cc], [min(pc, cp, cc), min(pc, lval), min(cp, rval)]


def example(n, f):
    table = rows(n, f)
    ct = histogram(table)
    counts, one = one_sides(ct)
    modes = ('coarse', 'left', 'right', 'full')
    records = {mode: witness(recode(table, mode)) for mode in modes}
    records['cap3'] = witness(table, upper=3)
    assert [records[k]['lambda'] for k in modes[:3]] == one
    assert max(records[k]['guaranteed'] for k in modes[:3]) == 0
    assert records['full']['guaranteed'] > 0
    # t = PP union CC. Flip t->not t on complete 2-by-2 subcycles.
    k = min(counts)
    eq = recode(table, 'coarse')
    used = Counter()
    w = {}
    for x, i, j in eq:
        w[x] = 1 + ((-1 if i == j else 1) if used[i, j] < k else 0)
        used[i, j] += 1
    assert margins(histogram(eq)) == margins(histogram(eq, w))
    eqct = histogram(eq, w)
    assert eqct[0, 0] + eqct[1, 1] == counts[0] + counts[3] - 2*k
    return {'n': n, 'z': threshold(n), 'D': len(table), 'PP_PC_CP_CC': counts,
            'tests': records,
            'coarse_PP_union_CC': {'binary': 0, 'real_L1': 2*k,
                 'weights_except_1': [[x, v] for x, v in w.items() if v != 1]}}


def holdout(f, ref):
    fixed = {(0, i) for i in ref['left_in']} | {(1, j) for j in ref['right_in']}
    out = []
    for n in HOLD:
        table = rows(n, f)
        ct = histogram(table)
        (g, _, _, _), one = one_sides(ct)
        lam, shore, _ = solve(ct)
        lam3 = solve(ct, 3)[0]
        assert lam == sum(cut(ct, shore))
        assert lam <= min(one) and min(one) <= one[0] and lam3 >= lam
        fixed_bound = max(0, g - sum(cut(ct, fixed)))
        assert fixed_bound <= max(0, g - lam)
        out.append([n, len(table), g, *one, lam, lam3, fixed_bound])
    strict = [n for n, d, g, c, l, r, a, b, p in out if a < g <= min(l, r)]
    summary = {'count': len(out), 'strict': len(strict), 'strict_first': strict[:8],
               'positive': {name: sum(row[2] > row[col] for row in out)
                            for col, name in enumerate(['coarse','left','right','full','cap3'], 3)},
               'fixed6000_positive': sum(row[-1] > 0 for row in out),
               'strict_fixed6000_positive': sum(row[0] in strict and row[-1] > 0 for row in out),
               'strict_cap3_positive': sum(row[0] in strict and row[2] > row[7] for row in out)}
    return {'fields': ['N', 'D', 'PP', 'lambda_coarse', 'lambda_left', 'lambda_right',
                       'lambda_full', 'lambda_cap3', 'lower_fixed6000'],
            'summary': summary, 'rows': out}


def main(write):
    f = sieve(max(HOLD))
    cases = [example(n, f) for n in CASES]
    results = {'cases': cases, 'transfer': holdout(f, cases[0]['tests']['full'])}
    path = ROOT / 'results.json'
    if write:
        path.write_text(json.dumps(results, separators=(',',':'), sort_keys=True)+'\n')
    assert json.loads(path.read_text()) == results
    for row in cases:
        t = row['tests']
        print(row['n'], row['z'], row['D'], row['PP_PC_CP_CC'])
        print({k:v['lambda'] for k,v in t.items()})
        print({k:v for k,v in t['full'].items() if k != 'weights_except_1'})
    print(results['transfer']['summary'])


if __name__=='__main__':
    main('--write' in sys.argv)
