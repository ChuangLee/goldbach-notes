"""Local affine search. One column per visible upper-triangular address."""
from itertools import combinations

P = 1000003
ONE, SIZE = (0, 0, 0), (0, 1, 0)
TARGET = (1, 1, 1)


def kernel(cols):
    """Fundamental dependencies over F_P in insertion order."""
    pivots = {}
    for i, v in enumerate(cols):
        d = {i: 1}
        for j, (s, z) in pivots.items():
            m = v[j]
            if m:
                v = [(a-m*b) % P for a, b in zip(v, s)]
                for k, t in z.items():
                    d[k] = (d.get(k, 0)-m*t) % P
        j = next((j for j, a in enumerate(v) if a), None)
        d = {k: t for k, t in d.items() if t}
        if j is None:
            yield d
        else:
            x = pow(v[j], -1, P)
            pivots[j] = ([x*a % P for a in v], {k: t*x % P for k, t in d.items()})


def components(n, free):
    groups = [{i} for i in range(n)]
    for dep in free:
        join = [g for g in groups if not g.isdisjoint(dep)]
        groups = [g for g in groups if g not in join] + [set.union(*join)]
    return groups


def solve(cols, y):
    *free, equation = kernel(cols+[y])
    if len(cols) not in equation:
        raise ValueError('target outside span')
    # y has coefficient 1. Null moves cannot mix different components.
    base = {i: -a % P for i, a in equation.items() if i < len(cols)}
    best, checks = base.copy(), 0
    for group in components(len(cols), free):
        support = group.intersection(base)
        if not support:
            continue
        z = [sum(cols[i][j]*base[i] for i in support) % P for j in range(len(y))]
        for k in range(len(support)):
            found = False
            for ix in combinations(sorted(group), k):
                checks += 1
                deps = list(kernel([cols[i] for i in ix]+[z]))
                if not deps or k not in deps[-1]:
                    continue
                for i in support:
                    del best[i]
                for j, i in enumerate(ix):
                    if j in deps[-1]:
                        best[i] = -deps[-1][j] % P
                found = True
                break
            if found:
                break
    return {i: (x+P//2) % P-P//2 for i, x in best.items()}, len(cols)-len(free), checks


def read(tables, n, address):
    k, i, j = address
    if not k:
        return n if i else 1
    return tables[k*n][i][j]


def evaluate(tables, n, program):
    return sum(w*read(tables, n, key) for key, w in program)


def mine(tables, scales):
    ns = list(range(4, max(tables)//max(scales)+1, 2))
    keys, cols = [ONE, SIZE], [[1]*len(ns), ns]
    width = len(tables[4])
    for k in scales:
        for i in range(width):
            for j in range(i, width):
                if i == j == 1:
                    continue
                key = k, i, j
                col = [read(tables, n, key) for n in ns]
                if any(col):
                    cols.append(col)
                    keys.append(key)
    y = [read(tables, n, TARGET) for n in ns]
    best, rank, checks = solve(cols, y)
    program = [(keys[i], w) for i, w in sorted(best.items())]
    residual = [evaluate(tables, n, program)-t for n, t in zip(ns, y)]
    if any(residual):
        raise ValueError('modular solution failed integer lift')
    return dict(rows=len(ns), scales=scales, basis=len(keys), rank=rank, prime=P,
                subsets=checks, support=len(best), cells=len(best)-sum(not a[0] for a, w in program),
                residual=max(map(abs, residual)), program=program)
