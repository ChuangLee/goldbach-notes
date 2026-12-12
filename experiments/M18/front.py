"""Only the forward pass sees M17's cells, terminal addresses and proposed moves."""
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'M17'))
from jump import graph, moves
from loop import recover
from machine import ignite


def send():
    root = HERE.parent/'M17'
    book = json.loads((root/'loop.json').read_text())
    book['cells'] = json.loads((root/'jump.json').read_text())['cells']
    options = moves(book)
    mobile, anchor = sorted(options, key=lambda i: -len(options[i]))
    choices = options[mobile]
    m = recover(book)
    h = graph(m['n'], m['core'])
    base = m['core'] + [m['buttons'][k] for k in 'AB']

    def fire(top, bottom):
        wires = base + [(h[anchor][0], h[i][0]) for i in top] + [(anchor, i) for i in bottom]
        return ignite(graph(m['n'], wires), m['limits'])['field']

    origin = fire([], [])
    def changed(s):
        return [i for i, (a, b) in enumerate(zip(origin, s)) if a != b]

    solos, mixed = [], []
    for i in choices:
        one = fire([i], [])
        many = fire([i], [j for j in choices if j != i])
        solos.append(sorted(set(changed(one)) - {i, anchor}))
        mixed.append(many)
    outside = sorted(set(changed(mixed[0])) - {anchor, *choices})
    assert all(c == mixed[0][v] for s in mixed for v, c in enumerate(s) if v not in choices)
    return dict(anchor=anchor, mobile=mobile, choices=choices, solos=solos,
                all_top_conflict=fire(choices, []) is None, outside=outside,
                echo=[mixed[0][i] for i in outside],
                words=[''.join(s[i] for i in choices) for s in mixed])


if __name__ == '__main__':
    obj = send()
    print(obj['choices'], list(map(len, obj['solos'])), obj['words'])
    Path(sys.argv[1]).write_text(json.dumps(obj, separators=(',', ':'))+'\n')
