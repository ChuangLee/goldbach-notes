"""Give two five-bit assignments the same free letter. Change it only inside the cut."""
from collections import Counter
from itertools import combinations, product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent


def get(path):
    return json.loads((HERE.parent/path).read_text())


def pool(view, labels, frame, pins):
    terms = [r for r in view['common'] if r[0]//2 in {a//2 for a in labels}]
    terms += view['unique'][frame]
    for bits in product(range(2), repeat=len(labels)):
        chosen = {a ^ (1-b) for a, b in zip(labels, bits)}
        if any(set(row) <= chosen for row in terms):
            continue
        if all(bits[2:2+pins]):
            yield ''.join(map(str, bits))


def tile(states, tags, letter):
    return [Counter(letter if s in tags else '' for s in states if s.startswith(cell))
            for cell in ('00', '10', '11')]


def times(l, r):
    out = Counter()
    for a, x in l.items():
        for b, y in r.items():
            out[a+b] += x*y
    return out


def run(tiles):
    a, b, c = Counter({'': 1}), Counter(), Counter({'': 1})
    for x, y, z in tiles:
        a, b, c = times(a, x), times(b, x)+times(c, y), times(c, z)
    return a, b, c


def diff(lhs, rhs):
    return [{w: a[w]-b[w] for w in sorted(a.keys() | b.keys()) if a[w] != b[w]}
            for a, b in zip(lhs, rhs)]


def lift():
    book = get('M21/tiles.json')
    view = get('M19/readout.json')['views']['ACD']
    labels = [4, 38, 20, 24, 44]
    frames = dict(A=(0, 1), B=(1, 1), C=(0, 0), D=(0, 2))
    pools = {k: list(pool(view, labels, *v)) for k, v in frames.items()}
    assert {k: [sum(c.values()) for c in tile(v, (), '')] for k, v in pools.items()} == book['tiles']
    free = sorted(set().union(*pools.values()) - set(pools['D']))
    lhs, rhs = book['splice']
    hits = []
    for pair in combinations(free, 2):
        op = {k: tile(v, pair, 'H') for k, v in pools.items()}
        if run(map(op.get, lhs)) == run(map(op.get, rhs)):
            hits.append((pair, op))
    (tags, op), = hits
    insert = tile(pools['B'], tags, 'R')

    def cut(word):
        return run([op[t] for t in word[:-1]] + [insert, op[word[-1]]])

    delta = diff(cut(lhs), cut(rhs))
    assert delta[1] == {'RH': 4, 'HR': -4}
    blocks = [r['block'] for r in get('M22/readout.json')]
    assert blocks[0] == blocks[1] == [[0, 1], [1, 0]]
    return dict(labels=labels, pools=pools, tags=tags, op=op, splice=book['splice'],
                common=run(map(op.get, lhs)), cut=insert, delta=delta, H=blocks[0])


if __name__ == '__main__':
    Path(sys.argv[1]).write_text(json.dumps(lift(), separators=(',', ':'))+'\n')
