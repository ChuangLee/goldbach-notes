"""Blind experiments followed by opening the materials for a direct comparison."""
import json
from pathlib import Path
from random import Random
import sys

from absent import chain, pack, play
from alien import action, decode, encode, grow, shared
from material import Signal, arithmetic, double, move, pool


def learn(g, split, folder, label):
    signal = Signal(g)
    names, rows, cuts, probes = grow(len(g), signal.ask)
    data = encode(rows, split)
    (folder/(label+'.bin')).write_bytes(data)
    assert decode(data) == (rows, split)
    # Reveal points only to audit what the one-bit learner produced.
    cells = [set(move(g, w)) for w in names]
    assert set.union(*cells) == set(range(len(g[0])))
    assert sum(map(len, cells)) == len(g[0])
    for i, row in enumerate(rows):
        for a, j in enumerate(row):
            out = {g[a][x] for x in cells[i] if g[a][x] != -1}
            assert out == (set() if j < 0 else cells[j])
            if j >= 0:
                assert rows[j][a] == i
    record = dict(names=names, cuts=cuts, probes=probes, queries=signal.calls,
                  cell_sizes=sorted(set(map(len, cells))), cells=len(rows),
                  shared2=sum(1 for _ in shared(data, 2)),
                  shared4=sum(1 for _ in shared(data)))
    return data, record


def listen(old, new, pairs):
    # Ask both learnt machines to keep a common prefix alive. See if one
    # insertion and two insertions sound different in just one machine.
    left, right = (Signal(list(zip(*decode(d)[0]))) for d in (old, new))

    def detects(p, u):
        def ask(m, k):
            return m.ask(p+u*k+p[::-1])
        return ask(right, 2) and not ask(right, 1) and ask(left, 1) and ask(left, 2)

    rng = Random(42)
    for _ in range(250):
        p = ()
        for _ in range(14):
            live = [p+(a,) for a in range(len(left.g))
                    if left.ask(p+(a,)) and right.ask(p+(a,))]
            if not live:
                break
            p = rng.choice(live)
            for u, v, _ in pairs:
                if detects(p, u):
                    i = 0
                    while i < len(p):
                        shorter = p[:i]+p[i+1:]
                        if detects(shorter, u):
                            p, i = shorter, 0
                        else:
                            i += 1
                    return p, u, v
    raise RuntimeError('no context')


def reverse(folder):
    g, h, k = double()
    old, before = learn(g, k, folder, 'old')
    new, after = learn(h, k, folder, 'new')
    a, _ = decode(old)
    pairs = [(u, v, t) for u, v, t in shared(new)
             if action(a, u) == action(a, v) == action(a, u+u)]
    p, u, v = listen(old, new, pairs)

    # This action itself doesn't change on the underlying material.
    physical = action(list(zip(*g)), u)
    assert all(action(list(zip(*m)), w) == physical for m in (g, h) for w in (u, v))
    read = [[len(move(m, p+u*i+p[::-1])) for i in range(4)] for m in (g, h)]
    assert [[int(x > 0) for x in row] for row in read] == [[1,1,1,1], [1,0,1,0]]
    return dict(before=before, after=after, twist=[5, 6], prefix=p, spells=[u, v],
                old_filters=len(pairs), physical=physical, echoes=read)


def extend(folder, points, sums, products, words):
    # Freeze the two spellings. Expand the material only after discovery.
    full = list(range(3, 97, 2))
    missing = [x for x in full if x not in points]
    mask = [0 if x in points else 1 << missing.index(x) for x in full]
    g = arithmetic(full, sums, products)
    rules = [[(i, j, mask[i] | mask[j]) for i, j in enumerate(row) if j >= 0]
             for row in g]
    program = []
    for w in words:
        edges = rules[w[0]]
        for a in w[1:]:
            edges = chain(edges, rules[a])
        program.append(edges)
    data = pack(len(missing), program)
    (folder/'absent.bin').write_bytes(data)
    needs = {w: [[x for j, x in enumerate(missing) if b >> j & 1]
                 for b in play(data, w)] for w in ('u', 'v', 'uu', 'uv', 'vu', 'vv')}
    # Open each minimal intervention and remove each of its elements in turn.
    for w, sets in needs.items():
        word = sum((words['uv'.index(a)] for a in w), ())
        for holes in sets:
            for drop in [None]+holes:
                xs = points+[x for x in holes if x != drop]
                assert Signal(arithmetic(xs, sums, products)).ask(word) == (drop is None)
    return dict(variables=missing, needs=needs)


def forward(folder):
    points, sums, products = pool()
    g = arithmetic(points, sums, products)
    data, record = learn(g, len(sums), folder, 'odd')
    # Reverse spellings give the inverse operation. Retain one orientation.
    pairs = [(u, v) for u, v, _ in shared(data) if set(u).isdisjoint(v)]
    u, v = min(pairs)

    def reveal(xs, graph, w):
        return sorted((xs[i], xs[j]) for i, j in action(list(zip(*graph)), w))

    common = reveal(points, g, u)
    assert common == reveal(points, g, v)
    breaks = {}
    for x in range(3, 97, 2):
        if x in points:
            continue
        xs = points+[x]
        g1 = arithmetic(xs, sums, products)
        actions = [reveal(xs, g1, w) for w in (u, v)]
        if actions[0] == actions[1]:
            continue
        squares = [reveal(xs, g1, w+w) for w in (u, v)]
        paths = []
        for w in (u, v):
            for start, _ in reveal(xs, g1, w+w):
                i = xs.index(start)
                path = [start]
                for a in w+w:
                    i = g1[a][i]
                    path.append(xs[i])
                paths.append(path)
        breaks[x] = dict(actions=actions, squares=squares, paths=paths)
    return dict(learned=record, points=points, sums=sums, products=products,
                disjoint=pairs, spells=[u, v], common=common, breaks=breaks,
                extension=extend(folder, points, sums, products, (u, v)))


if __name__ == '__main__':
    folder = Path(sys.argv[1])
    r = reverse(folder)
    f = forward(folder)
    print('cross', r['before']['cells'], r['after']['cells'], r['prefix'],
          r['spells'], len(r['physical']), r['echoes'])
    print('transfer', f['learned']['cells'], f['disjoint'], f['common'], f['breaks'])
    print('absent', f['extension']['needs'])
    (folder/'trace.json').write_text(json.dumps(dict(cross=r, transfer=f),
                                               separators=(',', ':'))+'\n')
