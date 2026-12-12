"""Pull an origin backwards through the two anonymous tables, then read both waves."""
from pathlib import Path
import sys
import numpy as np
from crawl import build, get, layers, rim, save, source, walk
from grow import encode, make


def half(table, target):
    # Reflect both ends of target in the SAME letter r. Land on a diagonal vv.
    # The new endpoint a is specified by (a,v) in r.
    s, inv = table
    x, y = np.where(s == s[tuple(target)])
    m, l = inv[x], inv[y]
    diag = {s[v, v]: v for v in range(len(s))}
    rows, cols = np.where((m >= 0) & (l >= 0) & np.isin(s[m, l], list(diag)))
    for k, r in zip(rows, cols):
        v = diag[s[m[k, r], l[k, r]]]
        j = np.flatnonzero(inv[:, r] >= 0)[0]
        yield (int(v), int(j), int(inv[j, r])), list(map(int, (x[k], y[k], m[k, r], l[k, r])))


def target_root(n, path):
    p, u = path['root']
    edits = path['edits'][:]
    near, far = source(n)[1][-1]
    base = build(n, edits)
    diag = [i for i in range(n) if all(s[i, i] == s[tuple(near)] for s, _ in base)]
    if diag:
        a, = diag
        witness = dict(loop=a)
    else:
        left, right = (dict(half(table, near)) for table in base)
        choices = left.keys() & right.keys()
        v, j, k = key = min(choices)
        witness = dict(count=len(choices), left=left[key], right=right[key])
        a = n+1+len(edits)
        edits.append([[a, v], [j, k]])
    del base
    b = n+1+len(edits)
    edits.append([[b, u], [a, p]])
    tables = build(n, edits)
    images = [[bool(s[a, a] == s[tuple(near)]), bool(s[a, b] == s[tuple(far)])]
              for s, _ in tables]
    return tables, edits, [a, b], dict(join=[near, far], witness=witness, images=images)


def names(n, edits):
    # Only the reader sees the permutation key.
    N = {563: 4096, 1899: 16384}[n]
    key = next(x['names'] for x in get('M22/readout.json') if x['n'] == n)
    P = list(map(int, encode(N, make())[0])) + [key['added']]
    for (a, v), (j, k) in edits:
        assert len(P) == a
        P.append(P[j]+P[k]-P[v])
    return P


def compare(n, tables, path, edits, root):
    first, second = [list(layers(tables, r)) for r in (path['root'], root)]
    arms = [rim(layer, root) for layer in second]
    P = names(n, edits)
    return dict(extra=edits[len(path['edits']):], root=root, tags=[P[i] for i in root],
                levels=[[len(s) for s in wave] for wave in (first, second)],
                diff=[[k, sorted(x-y), sorted(y-x)] for k, (x, y) in
                      enumerate(zip(first, second, strict=True)) if x != y],
                arms=arms, read=[sorted(P[v] for v in row) for row in arms])


def reflect(tables, path, target, P):
    # Each pair just emitted by the second root becomes an exchange of its own.
    rows = []
    for k, pair in enumerate(target['arms']):
        if len(pair) != 2:
            continue
        wave = list(layers(tables, pair))
        ports = [rim(layer, path['root']) for layer in wave]
        rows.append(dict(k=k, pair=pair, levels=list(map(len, wave)), ports=ports,
                         read=[sorted(P[v] for v in row) for row in ports]))
    return rows


def fork(n, path):
    t = path['stages'][-1]['ports']
    a = n+1+len(path['edits'])
    out = {}
    for label, i in [('fill', -3), ('jump', -2)]:
        edits = path['edits']+[[[a, t[1]], [t[3], t[i]]]]
        wave = walk(build(n, edits), path['root'])
        P = names(n, edits)
        out[label] = dict(edit=edits[-1], tag=P[a], depth=len(wave['levels'])-1,
                          tail=[P[v] if v is not None else None for v in wave['ports'][38:]])
    edits.append([[a+1, n], [a, path['root'][0]]])
    out['double'] = compare(n, build(n, edits), path, edits, [a, a+1])
    return out


def read(n, path):
    tables, edits, root, target = target_root(n, path)
    target.update(compare(n, tables, path, edits, root))
    target['return'] = reflect(tables, path, target, names(n, edits))
    P = names(n, path['edits'])
    seq = path['stages'][-1]['ports']
    data = dict(n=n, births=P[n+1:], depths=[len(s['levels'])-1 for s in path['stages']],
                spine=[P[v] if v is not None else None for v in seq], target=target)
    if n == 563:
        data.update(fork(n, path))
    print(n, target['tags'], target['images'], target['read'], flush=True)
    return data


if __name__ == '__main__':
    dest = Path(sys.argv[1])
    save(dest/'readout.json', [read(n, get(f'M23/path{n}.json')) for n in (563, 1899)])
