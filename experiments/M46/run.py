"""R11 adapter, anonymous join experiment and a pair of invisible moves."""
from array import array
from collections import Counter, defaultdict
from itertools import combinations
import json
from math import isqrt, log, prod
from pathlib import Path
import sys

from joint import compile_rule, display, observe, read

ROOT = Path(__file__).resolve().parents[2]
WORLDS = ROOT/'x/rev/pred/worlds'
NAMES = ('cheap_65536_0.1_OL4-MLB-WZ3', 'cheap_16384_0.3_OL4-MLB-WZ3')
SCALE = 100000
SIZES = [1 << n for n in (16, 18, 20, 22)]
EXTRA = 999990


def sieve(n):
    least = array('I', range(n))
    for p in range(3, isqrt(n)+1, 2):
        if least[p] == p:
            for j in range(p*p, n, 2*p):
                if least[j] == j:
                    least[j] = p
    return least


def shape(small, r):
    # Grow the downward-closed family of named squarefree products.
    faces = [(1, 0)]
    for q in small:
        faces += [(d*q, i+1) for d, i in faces if d*q <= r]
    sizes = Counter(i for _, i in faces)
    return tuple(sizes[i] for i in range(5))


def book(n, least):
    # All possible odd small supports. No p, R11 weights or m labels survive.
    r = isqrt(n)
    atoms = [i for i in range(3, isqrt(r)+1, 2) if least[i] == i]
    full = {}
    for size in range(len(atoms)+1):
        if prod(atoms[:size]) >= n:
            break
        for block in combinations(atoms, size):
            if prod(block) < n:
                full[block] = shape(block, r)
    assert len(atoms) < 5 or prod(atoms[:5]) > r
    return full


def infer(books):
    rows = {h for z in books for h in z.values()}
    missing = [h[1] for h in rows if sum(h) < 1 << h[1]]
    return compile_rule(len(next(iter(rows)))-1, min(missing), max(h[1] for h in rows))


def records(n, least):
    r = isqrt(n)
    for m in range(3, n-1, 2):
        if least[n-m] != n-m:
            continue
        v, factors = m, []
        while v > 1:
            q = least[v]
            factors.append(q)
            v //= q
        small = tuple(q for q in factors if q*q <= r)
        middle = tuple(q for q in factors if q*q > r and q <= r)
        yield m, factors, small, middle


def fiber(n, least, shapes, rule):
    for m, _, left, right in records(n, least):
        hits = tuple(i for i in range(1, isqrt(n)+1) if m % i == 0)
        columns = [('d', d) for d in hits] + [('L', left), ('R', right)]
        pulse = observe(rule, shapes[tuple(sorted(set(left)))], len(right))
        yield tuple(columns), pulse, 0 if left else 1-len(right)


def check_move(n, least, shapes, rule, raw):
    # Whole multiset of each side fixed, along with every single named hit.
    diff = Counter()
    packets = [[0]*6 for _ in range(3)]
    direct = [0]*3
    for value, (columns, pulse, target) in zip(raw, fiber(n, least, shapes, rule), strict=True):
        assert value in (0, 1, 2)
        for key in columns:
            diff[key] += value-1
        for i, weight in enumerate((1, value, 2-value)):
            for j, v in enumerate(pulse):
                packets[i][j] += v*weight
            direct[i] += target*weight
    assert not any(diff.values())
    assert len({tuple(z[:-1]) for z in packets}) == 1
    bounds = [read(rule, p) for p in packets]
    assert bounds[1][1] < 0 < bounds[0][0]
    assert all(lo <= t*rule['unit'] <= hi for t, (lo, hi) in zip(direct, bounds))
    return dict(counts=[raw.count(i) for i in range(3)],
                classes={k: sum(a == k for a, _ in diff) for k in ('d', 'L', 'R')},
                packets=packets, direct=direct, scaled_bounds=bounds)


def samples(n, least, shapes, selectors):
    r = isqrt(n)
    hist = defaultdict(lambda: [0, 0, 0])
    examples = {}
    tags = {}
    for m, factors, left, middle in records(n, least):
        small = tuple(sorted(set(left)))
        freq = hist[shapes[small], len(middle)]
        freq[0] += SCALE
        if len(factors) > 1:
            for q in factors:
                if q not in tags:
                    tags[q] = str(int(10*log(q)/log(n)))
            key = ','.join(tags[q] for q in factors)
            for i, table in enumerate(selectors, 1):
                freq[i] += table.get(key, SCALE)
        # For the reverse move, collect actual rows with no named composite hits.
        visible = [q for q in factors if q <= r]
        if (len(visible) <= 3 and len(visible) == len(set(visible))
                and (len(visible) < 2 or visible[0]*visible[1] > r)):
            examples.setdefault((small, middle), m)
    return hist, examples


def rectangle(n, examples, shapes, rule):
    for s, t in examples:
        if len(s) != 1 or len(t) != 2 or (s, ()) not in examples or ((), t) not in examples:
            continue
        keys = [((), ()), (s, t), (s, ()), ((), t)]
        cells = [examples[k] for k in keys]
        # Match every individual divisibility test, including composites.
        for d in range(1, isqrt(n)+1):
            assert sum(x % d == 0 for x in cells[:2]) == sum(x % d == 0 for x in cells[2:])
        pulses = [observe(rule, shapes[left], len(right)) for left, right in keys]
        packets = [list(map(sum, zip(*pair))) for pair in (pulses[:2], pulses[2:])]
        assert packets[0][:-1] == packets[1][:-1]
        assert read(rule, packets[0])[0] > 0 > read(rule, packets[1])[1]
        return dict(atoms=[s, t], m=cells, p=[n-x for x in cells], packets=packets)
    return None


def experiment(rule, hist):
    out = [[0]*6 for _ in range(3)]
    check = [0, 0, 0]
    for (h, d), weights in sorted(hist.items()):
        action = observe(rule, h, d)
        lo, hi = read(rule, action)
        direct = 1-d if not h[1] else 0
        assert lo <= direct*rule['unit'] <= hi
        for i, w in enumerate(weights):
            for j, v in enumerate(action):
                out[i][j] += v*w
            check[i] += direct*w
    scale = out[0][0]
    entry = dict(scale=scale, packets=out)
    return entry, [round(z/scale, 7) for z in check]


def run(folder):
    selectors = []
    for name in NAMES:
        table = json.loads((WORLDS/(name+'.json')).read_text())
        assert table['kind'] == 'cell' and table['G'] == 10
        selectors.append({k: round(v*SCALE) for k, v in table['w'].items()})
    least = sieve(max(SIZES))
    books = {n: book(n, least) for n in SIZES}
    rule = infer(books.values())
    print(rule)
    readings, audit = {}, {}
    for n in SIZES+[EXTRA]:
        shapes = books[n] if n in books else book(n, least)
        hist, examples = samples(n, least, shapes, selectors)
        entry, direct = experiment(rule, hist)
        witness = rectangle(n, examples, shapes, rule)
        report = display(rule, entry)
        readings[n] = entry
        audit[n] = dict(direct=direct, outputs=report, rectangle=witness,
                        hist=[[h, d, w] for (h, d), w in sorted(hist.items())])
        print(n, direct, [v['bracket'] for v in report], witness and witness['m'])
    base = SIZES[0]
    raw = Path(__file__).with_name('move.bin').read_bytes()
    move = check_move(base, least, books[base], rule, raw)
    print('move', move)
    audit[base]['move'] = move
    data = dict(rule=rule, move=move['packets'], columns=['real', *NAMES], readings=readings)
    for name, obj in [('joint', data), ('run', audit)]:
        (folder/(name+'.json')).write_text(json.dumps(obj, separators=(',', ':'))+'\n')


if __name__ == '__main__':
    run(Path(sys.argv[1]))
