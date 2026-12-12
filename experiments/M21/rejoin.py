"""M15 reads a replacement join without any of M16's axes or output lists."""
from pathlib import Path
import json
import sys
import numpy as np

from braid import HERE, axes, save
sys.path.insert(0, str(HERE.parent / 'M15'))
from planes import run
from readout import walk


def read_plane(n, join):
    packet = json.loads((HERE.parent/'M15'/f'packet{n}.json').read_text())
    ops = list(map(np.asarray, packet['ops'][:-1]+[join]))
    s, _, history = run(n, ops)
    result = walk(s, ops, packet['masks'])
    return s, history[-1][:2], result


def reconstruct(dest, rec):
    n = rec['size']
    s, classes, result = read_plane(n, rec['join'])
    pairs = json.loads((dest/f'pairs{n}.json').read_text())
    recovered, = result['outputs']
    assert sorted(recovered) == sorted([i, j] for i, j in pairs if i <= j)
    # Check the entire emitted partition against the combined M16 chart.
    a, b = axes(json.loads((HERE.parent/'M16'/f'fork{n}.json').read_text()))
    y = np.array(a)+np.array(b)
    y //= np.gcd.reduce(np.abs(y))
    sums = np.add.outer(y, y)
    assert classes[0] == len(np.unique(sums))
    assert np.array_equal(sums, sums.ravel()[s])
    tag = s[tuple(recovered[0])]
    assert np.array_equal(np.argwhere(s == tag), sorted(pairs))
    bands = []
    for r in result['routes']:
        l, u = sorted(int(sums.ravel()[i]) for i in r['ends'])
        bands.append([l, u, int(r['span']), int(r['weight'])])
    out = dict(size=n, classes=classes, pairs=len(recovered), bands=bands,
               target=int(sums[tuple(recovered[0])]))
    print(out, flush=True)
    return out


if __name__ == '__main__':
    dest = Path(sys.argv[1])
    recs = json.loads((dest/'mix.json').read_text())
    save(dest, 'plane', [reconstruct(dest, row) for row in recs])
