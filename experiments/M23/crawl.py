"""Propagate the two ends of the M22 block by the residual of the two splices."""
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'M22'))
from mature import get, plane, save, source


def compile_rows(s):
    # Every letter in one of these two planes is a partial matching R.
    n = len(s)
    inv = np.full((n, int(s.max())+1), -1, dtype=np.int16)
    inv[np.arange(n)[:, None], s] = np.arange(n)
    assert np.count_nonzero(inv >= 0) == n*n
    return s, inv


def exits(table, i, j):
    # K = RH-HR with H exchanging i,j. Outside i,j column i is
    # R[:,j]-R[:,i]. The internal off-diagonal is R[i,i]-R[j,j].
    # A two-end output needs a hit on both rows. Iterate letters hitting i.
    s, inv = table
    a = np.arange(len(s))
    b = inv[j, s[i]]
    first = (a != i) & (a != j)
    second = (b >= 0) & (b != i) & (b != j)
    diag = (a == i).astype(np.int8) - (b == j)
    both = first.astype(np.int8) + second + abs(diag) == 2
    x, y = a[both], b[both]
    return zip(np.minimum(x,y).tolist(), np.maximum(x,y).tolist())


def layers(tables, root):
    old, layer = set(), {tuple(sorted(root))}
    while layer:
        yield layer
        old.update(layer)
        out = set()
        for i, j in layer:
            for table in tables:
                out.update(exits(table, i, j))
        layer = out-old


def rim(layer, root):
    return sorted({v for ab in layer if set(ab).intersection(root)
                   for v in ab if v not in root})


def walk(tables, root):
    levels, ports, touches = [], [], []
    for layer in layers(tables, root):
        levels.append(len(layer))
        edge = rim(layer, root)
        touches.append(sorted(e for e in layer if set(e).intersection(root)))
        assert len(edge) <= 1
        ports.append(edge[0] if edge else None)
    return dict(levels=levels, ports=ports, touches=touches)


def build(n, edits):
    ops, joins = source(n)
    first = get(f'M22/edit{n}.json')['add']
    return [compile_rows(plane(n+1+len(edits), ops+[joins[j], first[j]]+edits))
            for j in (0,1)]


def advance(n, dest):
    root = [get(f'M22/edit{n}.json')['row'], n]
    edits, stages = [], []
    while True:
        tables = build(n, edits)
        view = walk(tables, root)
        stages.append(view)
        path = view['ports']
        print(n, len(edits), len(path)-1, path[-3:], flush=True)
        if path[-1] is None:
            break
        # Repeat the first operation on the last available port.
        edits.append([[n+1+len(edits),path[1]], [path[2],path[-1]]])
        del tables
    save(dest/f'path{n}.json', dict(root=root, edits=edits, stages=stages))


if __name__ == '__main__':
    for n in map(int,sys.argv[2:]):
        advance(n,Path(sys.argv[1]))
