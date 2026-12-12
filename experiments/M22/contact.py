"""A collision keeps a row and three end ports. Forget the crossing address."""
from itertools import combinations
from pathlib import Path
import sys


def touch(s):
    import numpy as np

    n = len(s[0])
    # One representative per common refinement cell suffices.
    counts = [int(a.max())+1 for a in s]
    code = (s[0].astype(np.int64)*counts[1]+s[1])*counts[2]+s[2]
    _, witness = np.unique(code, return_index=True)
    cells = [a.ravel()[witness] for a in s]
    pairs = {ab: set() for ab in combinations(range(3), 2)}
    joint = set()
    rows = np.arange(n)
    for r in rows:
        arms = []
        index = np.arange(len(witness))
        for a, c, num in zip(s, cells, counts):
            hits = np.full(num, -1, dtype=np.int32)
            hits[a[r]] = rows
            # A new port may give the same colour two exits. Split the
            # current witness at every such exit before continuing.
            arm = hits[c[index]]
            extra = np.flatnonzero(hits[a[r]] != rows)
            if len(extra):
                matches = [np.flatnonzero(c[index] == a[r,col]) for col in extra]
                copies = np.concatenate(matches)
                index = np.r_[index, index[copies]]
                arms = [np.r_[x, x[copies]] for x in arms]
                arm = np.r_[arm, np.repeat(extra, list(map(len, matches)))]
            arms.append(arm)
        x, y, z = arms
        full = (x >= 0) & (y >= 0) & (z >= 0) & (x != y) & (x != z) & (y != z)
        joint.update(zip(*(a[full].tolist() for a in arms)))
        for (i, j), links in pairs.items():
            u, v = arms[i], arms[j]
            live = (u >= 0) & (v >= 0) & (u != v)
            links.update((min(p,q), max(p,q)) for p,q in zip(u[live].tolist(), v[live].tolist()))
    return dict(n=n, links=[sorted(t) for t in pairs.values()], joint=sorted(joint))


def repair(tape):
    # Read just three unlabelled undirected graphs and one ternary relation.
    neighbors = {}
    for (i,j), edges in zip(combinations(range(3), 2), tape['links']):
        adj = [set() for _ in range(tape['n'])]
        for u,v in edges:
            adj[u].add(v)
            adj[v].add(u)
        neighbors[i,j] = neighbors[j,i] = adj

    def split(k):
        i, j = [a for a in range(3) if a != k]
        out = set()
        for w in range(tape['n']):
            for u in neighbors[k,i][w]:
                for v in neighbors[k,j][w] - {u}:
                    row = [w]*3
                    row[i], row[j] = u,v
                    out.add(tuple(row))
        return out

    joined = set(map(tuple, tape['joint']))
    paths = [split(k) for k in range(3)]
    k = min(range(3), key=lambda i: len(paths[i]))
    assert joined <= paths[k]
    missing, = paths[k] - joined
    outside = set()
    for i in range(3):
        if i != k:
            outside.update(neighbors[k,i][missing[i]] - set(missing))
    row, = outside
    fresh = tape['n']
    return dict(sizes=list(map(len, paths)), center=k, missing=missing, row=row,
                add=[[[fresh, missing[k]], [row, u]] for u in missing])


def grow(tmp, n):
    import numpy as np
    from mature import save

    s = [np.load(tmp/f's{n}-{i}.npy') for i in range(3)]
    tape = touch(s)
    save(tmp/f'touch{n}.json', tape)
    result = repair(tape)
    print(n, list(map(len,tape['links'])), len(tape['joint']), result, flush=True)
    save(tmp/f'edit{n}.json', result)


if __name__ == '__main__':
    for size in (563,1899):
        grow(Path(sys.argv[1]), size)
