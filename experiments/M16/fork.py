"""Cut the last join. Let the unlabelled holes generate competing joins."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import lsqr

from switch import bands, feedback, read, project

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'M15'))
from planes import run


def axes(n, ops, s, d):
    # Pin the most frequent displacement horizontally. Lift the lowest-mass row.
    a, b = divmod(np.bincount(d.ravel()).argmax(), n)
    c = np.bincount(s.ravel())[s].sum(1).argmin()
    rows = [(i, j, *op[0]) for op in ops for i, j in op[1:]]
    m = len(rows)
    R = coo_matrix((np.tile([1., 1., -1., -1.], m),
                    (np.arange(m).repeat(4), np.ravel(rows))), shape=(m, n)).tocsr()
    free = np.setdiff1d(np.arange(n), [a, b, c])
    u, y = np.zeros((2, n))
    u[b] = y[c] = 1
    A = R[:, free]
    for z in (u, y):
        z[free] = lsqr(A, -(R @ z), atol=1e-13, btol=1e-13, iter_lim=5*n)[0]

    dy = np.diff(np.unique(y.round(5))).min()
    v = np.rint((y - y.min()) / dy).astype(int)
    # Fix the sign towards c, then align the starts of the first two layers.
    u -= np.median(u[v == 0]) * (1-v) + np.median(u[v == 1]) * v
    if u[c] > 0:
        u *= -1
    dx = min(np.diff(np.sort(u[v == j])).min() for j in (0, 1))
    u -= u[v == 0].min() * (1-v) + u[v == 1].min() * v
    x = np.rint(u / dx).astype(int)
    assert not (R @ v).any() and not (R @ x).any()
    return x, v, c


def tilts(strands):
    # All k right ends must lie within width-1 of every left end.
    k = len(strands)
    width = sum(r-l+1 for l, r in strands)
    slack = lambda i, j: width - 1 - k*(strands[i][1] - strands[j][0])
    high = min(slack(i, j)//(i-j) for i in range(k) for j in range(i))
    low = -min(slack(j, i)//(i-j) for i in range(k) for j in range(i))
    return [t for t in range(low, high+1) if np.gcd(k, t) == 1]


def fuse_once(n, ops, ids, weights, labels, y):
    order = labels.argsort(kind='stable')
    near = np.diff(labels[order]) == 0
    i, j = order[:-1][near], order[1:][near]
    best = (weights[i]*weights[j]).argmax()
    join = sorted([sorted(divmod(ids[r], n)) for r in (i[best], j[best])])
    s, _, h = run(n, ops + [join])
    # Check all emitted classes against the proposed folding.
    p = np.add.outer(y, y)
    assert h[-1][-1] == 0 and h[-1][0] == len(np.unique(labels))
    assert np.array_equal(p, p.ravel()[s])
    return dict(join=join, merged=len(i), classes=h[-1][:2])


def fork(packet):
    n, ops, masks = packet['n'], packet['ops'][:-1], packet['masks']
    s, d, _ = run(n, ops)
    x, v, c = axes(n, ops, s, d)
    del d
    k = len(np.unique(v))
    ids, w = np.unique(s, return_counts=True)
    X, V = [z[ids//n] + z[ids % n] for z in (x, v)]
    assert len(set(zip(X, V))) == len(ids)
    strands = []
    for mask in masks:
        dark = ~np.isin(ids, s[np.ix_(mask, mask)])
        row = []
        for j in range(k):
            keep = dark & (V == j)
            _, l, r = bands(X[keep], w[keep])
            row.append([l, r])
        strands.append(row)
    proposals = [tilts(row) for row in strands]
    machine = dict(n=n, axes=[x, v], pivot=c, layers=np.bincount(v), before=len(ids),
                   strands=strands, proposals=proposals, worlds=[])
    for t in sorted(set().union(*proposals), key=abs):
        y = k*x + t*v
        assert len(np.unique(y)) == n
        world = fuse_once(n, ops, ids, w, k*X + t*V, y)
        machine['worlds'].append(dict(t=t, **world))
    routes = read(machine, masks)
    for world, route in zip(machine['worlds'], routes):
        e = route['endpoint']
        y = project(machine, world)
        pairs = np.argwhere(np.triu(np.add.outer(y, y) == e))
        world.update(route, pairs=pairs, preclasses=len(np.unique(s[tuple(pairs.T)])))
    machine['switch'] = feedback(machine, masks)
    return machine


if __name__ == '__main__':
    for path in sys.argv[1:]:
        obj = fork(json.loads(Path(path).read_text()))
        out = Path('fork%d.json' % obj['n'])
        out.write_text(json.dumps(obj, default=lambda a: a.tolist(), separators=(',', ':')) + '\n')
        print(out, obj['proposals'], obj['switch']['transition'], flush=True)
