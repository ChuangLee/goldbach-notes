"""Run the old anonymous double table. Keep the three partitions separate."""
from pathlib import Path
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'M15'))
from planes import run


def get(path):
    return json.loads((HERE.parent/path).read_text())


def save(path, data):
    path.write_text(json.dumps(data, separators=(',', ':'))+'\n')


def source(n):
    ops = get(f'M15/packet{n}.json')['ops'][:-1]
    joins = [w['join'] for w in get(f'M16/fork{n}.json')['worlds']]
    joins += [next(m['join'] for m in get('M21/mix.json') if m['size'] == n)]
    return ops, joins


def plane(n, ops):
    s, _, history = run(n, ops)
    assert history[-1][-1] == 0
    # Rename classes independently. Only partition membership survives.
    _, ids = np.unique(s, return_inverse=True)
    return ids.reshape(s.shape).astype(np.int32)


def prepare(tmp, n):
    ops, joins = source(n)
    for h, join in enumerate(joins):
        s = plane(n, ops+[join])
        np.save(tmp/f's{n}-{h}', s)
        print(n, h, int(s.max()+1), flush=True)


if __name__ == '__main__':
    for N in (563, 1899):
        prepare(Path(sys.argv[1]), N)
