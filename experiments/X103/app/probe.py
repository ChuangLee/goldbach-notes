"""Independent trial division and exhaustive cut search for N=6000."""
from collections import Counter
from itertools import product
from math import gcd, isqrt
from pathlib import Path
import json


def tag(m):
    for d in range(2, isqrt(m) + 1):
        if m % d == 0:
            return d
    return 0


def enumerate_cuts(counts, upper):
    # Force P left in and P right out. For fixed left choices each right
    # vertex minimizes its own contribution. Multiplicity counts all ties.
    by_column = {}
    for (i, j), c in counts.items():
        if i or j:
            by_column.setdefault(j, []).append((i, c))
    left = sorted({i for i, j in counts if i})
    best = sum(counts.values()) * upper + 1
    ways = 0
    for mask in product((0, 1), repeat=len(left)):
        choice = dict(zip(left, mask))
        choice[0] = 1
        val, mult = 0, 1
        for j, col in by_column.items():
            out = (upper-1)*sum(c for i, c in col if choice[i])
            inn = sum(c for i, c in col if not choice[i])
            val += min(out, inn) if j else out
            if j and out == inn:
                mult *= 2
        if val < best:
            best, ways = val, mult
        elif val == best:
            ways += mult
    return (best, ways, 2**len(left))


def main():
    data = json.loads((Path(__file__).resolve().parent/'results.json').read_text())
    obj = data['cases'][0]
    assert obj['n'] == 6000
    rows = {}
    for x in range(2001,3000,2):
        i, j = tag(x), tag(6000-x)
        if gcd(x,6000) == 1 and (i == 0 or i > 6) and (j == 0 or j > 6):
            rows[x] = (i, j)
    assert len(rows) == obj['D']
    for mode, doc in obj['tests'].items():
        upper = doc['upper']
        table = {x: (min(i,1) if mode in ('coarse','right') else i,
                     min(j,1) if mode in ('coarse','left') else j)
                 for x, (i,j) in rows.items()}
        counts = Counter(table.values())
        val, ties, masks = enumerate_cuts(counts,upper)
        print(mode, 'lambda', val, 'optimal cuts', ties, 'left masks', masks)
        assert val == doc['lambda']
        weights = dict(doc['weights_except_1'])
        assert weights.keys() <= rows.keys()
        assert all(0 <= w <= upper for w in weights.values())
        for side in (0,1):
            delta = Counter()
            for x, w in weights.items():
                delta[table[x][side]] += w-1
            assert not any(delta.values())
        assert sum(weights.get(x,1) for x, t in table.items() if t==(0,0)) == doc['guaranteed']
        assert sum((i in doc['left_in'])-(j in doc['right_in']) for i,j in table.values()) == doc['Z']
    doc = obj['tests']['full']
    w = dict(doc['weights_except_1'])
    parity = {x:w.get(x,1) for x in rows}
    xor_total = sum(((i in doc['left_in']) ^ (j in doc['right_in'])) for i,j in rows.values())
    assert xor_total == 102 and xor_total-2*doc['lambda'] == 4
    for x in (2917,2939,2963,2999):
        assert rows[x] == (0,0) and parity[x] == 1
        parity[x] = 0
    for x in (2009,2021):
        assert parity[x] == 0
        parity[x] = 2
    assert sum(parity.values()) == len(rows)
    assert sum(parity[x] for x,t in rows.items() if t == (0,0)) == 0
    for side in (0,1):
        delta = Counter()
        for x, w in parity.items():
            delta[rows[x][side]] += w-1
        assert all(c % 2 == 0 for c in delta.values())
    print('XOR', xor_total, 'parity-only plus exact total allows zero PP')
    # The binary word for equality is itself a cut. On real weights the
    # same target drops by two on a rectangle, even with the refined labels.
    for i, j in sorted(set(rows.values())):
        if i and j and {(0,0), (i,0), (0,j), (i,j)} <= set(rows.values()):
            points = [next(x for x in rows if rows[x] == a) for a in [(0,0),(0,j),(i,0),(i,j)]]
            print('rectangle', i, j, points)
            break


if __name__ == '__main__':
    main()
