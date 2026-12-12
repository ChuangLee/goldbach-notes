"""Exchange the sole unambiguous pair of leaves, then let the book rewrite itself."""
from collections import Counter
from pathlib import Path
import json
import sys

from loop import TRIPLES, cycle, graph, partition, render, strip, wires


def moves(book):
    cells = book['cells']
    g = graph(len(cells), book['core'])
    count = Counter(cells)
    return {i: [j for j, row in enumerate(g) if j != i and len(row) == 1
                and cells[row[0]] == cells[g[i][0]]]
            for i, c in enumerate(cells) if count[c] == 1 and len(g[i]) == 1}


def jump(book):
    before = moves(book)
    (i, j), = [(i, options[0]) for i, options in before.items() if len(options) == 1]
    c = book['cells'].copy()
    c[i], c[j] = c[j], c[i]
    old = render(book)
    first = render(dict(book, cells=c))
    new = strip(first)
    assert new['cells'] != partition([c])
    assert new['cells'] != partition([book['cells']])
    assert wires(cycle(new)) == wires(first)
    delta = {word: sum(a != b for a, b in zip(old['states'][word]['field'],
                                            first['states'][word]['field'], strict=True))
             for word in TRIPLES}
    return dict(swap=[i, j], before=before, after=moves(new), delta=delta, cells=new['cells'])


if __name__ == '__main__':
    bundle = json.loads(Path(sys.argv[1]).read_text())
    result = jump(bundle)
    Path(sys.argv[2]).write_text(json.dumps(result, separators=(',', ':')) + '\n')
    print({k: v for k, v in result.items() if k != 'cells'})
