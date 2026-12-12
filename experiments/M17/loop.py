"""A partition of the ports recovers the four missing wires and prints itself."""
from collections import Counter
import json
from pathlib import Path
import random
import sys
from machine import buttons, graph, play

TRIPLES = ['BCD', 'ACD', 'ABD', 'ABC']


def partition(columns):
    ids = {}
    return [ids.setdefault(row, len(ids)) for row in zip(*columns, strict=True)]


def strip(machine):
    fields = [machine['states'][w]['field'] for w in TRIPLES]
    return dict(core=machine['core'], limits=machine['limits'], cells=partition(fields))


def recover(book):
    cells = book['cells']
    g = graph(len(cells), book['core'])
    weights = Counter(cells)
    d = [i for i, c in enumerate(cells) if weights[c] == 1]
    assert len(d) == 2 and all(len(g[i]) == 1 for i in d)
    c = [g[i][0] for i in d]
    a, b = buttons(g, cells, [cells[i] for i in c])
    return dict(n=len(cells), core=book['core'], limits=book['limits'],
                buttons=dict(A=a, B=b, C=c, D=d))


def render(book):
    machine = recover(book)
    machine['states'] = {w: play(machine, w) for w in TRIPLES}
    return machine


def cycle(book):
    machine = render(book)
    result = strip(machine)
    assert result['cells'] == partition([book['cells']])
    assert play(machine, 'ABCD')['field'] is None
    return machine


def wires(machine):
    return {tuple(sorted(e)) for e in machine['buttons'].values()}


def shuffled(book):
    rng = random.Random(17)
    cells = book['cells']
    p = rng.sample(range(len(cells)), len(cells))
    k = len(set(cells))
    names = rng.sample(range(k), k)
    new = [None]*len(cells)
    for i, cell in enumerate(cells):
        new[p[i]] = names[cell]
    return dict(limits=book['limits'], cells=new, core=[[p[i], p[j]] for i, j in book['core']]), p


if __name__ == '__main__':
    if len(sys.argv) == 3:
        source = json.loads(Path(sys.argv[1]).read_text())
        b = strip(source)
        assert wires(cycle(b)) == wires(source)
        Path(sys.argv[2]).write_text(json.dumps(b, separators=(',', ':')) + '\n')
    else:
        b = json.loads(Path(sys.argv[1]).read_text())
    m = cycle(b)
    other, p = shuffled(b)
    assert wires(cycle(other)) == {tuple(sorted((p[i], p[j]))) for i, j in wires(m)}
    print(json.dumps(dict(cells=len(set(b['cells'])), edges=sorted(wires(m)),
                          period=1, renamed=True), separators=(',', ':')))
