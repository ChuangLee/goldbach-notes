"""Reproduce the two short-distance laws of a pair of finite homometric sets."""
from collections import Counter
from itertools import product, combinations
from math import comb
import json


def distribution(n, k, sign):
    # Number of exchangeable coordinates for +, of equal ones for -.
    if sign == '+':
        return Counter({2**j: comb(k, j)*n**(k-j)*comb(n, 2)**j
                        for j in range(k+1)})
    return Counter({n**j: comb(k, j)*(n*(n-1))**(k-j)
                    for j in range(k+1)})


def price(multiplicity):
    # All unordered pairs are processed, including the loops.
    M = sum(s*c for s, c in multiplicity.items())
    pairs = M*(M+1)//2
    close = sum(s*(s-1)*c for s, c in multiplicity.items())
    cost = (sum(min(s, t)*a*b for s, a in multiplicity.items()
                for t, b in multiplicity.items())+M)//2
    return dict(size=M, pairs=pairs, close_ordered=close, cost=cost,
                cost_fraction=round(cost/pairs, 9),
                singleton_fraction=round(multiplicity[1]/M, 9))


def bursts(xs, r):
    clusters = []
    for x in sorted(xs):
        if not clusters or x-clusters[-1][-1] > r:
            clusters.append([])
        clusters[-1].append(x)
    return clusters


def difference(xs):
    return Counter(x-y for x in xs for y in xs)


def paths(xs, r):
    # All patterns with minimum 0 and diameter at most r.
    ys = set(xs)
    count = Counter()
    for x in xs:
        js = tuple(j for j in range(1, r+1) if x+j in ys)
        for k in range(len(js)+1):
            count.update((0,)+s for s in combinations(js, k))
    return count


def connected(xs, r):
    count = Counter()
    for c in bursts(xs, r):
        count.update(difference(c))
    return count


def clock(xs, r):
    # For every cluster pair pay for the smaller side; check actual intervals.
    b = bursts(xs, r)
    who = {x: j for j, c in enumerate(b) for x in c}
    duty = {}
    for i, x in enumerate(xs):
        for y in xs[:i+1]:
            if (len(b[who[x]]), x) <= (len(b[who[y]]), y):
                p, q = x, y
            else:
                p, q = y, x
            duty.setdefault((p, who[q]), []).append(p+q)
    assert all(max(v)-min(v) <= r for v in duty.values())
    cost = price(Counter(map(len, b)))
    assert len(duty) == cost['cost']
    return cost


def small(n, k, marks):
    digitbase = 2**(n+2)
    offsets = [sum((1 << h)*digitbase**j for j, h in enumerate(ds))
               for ds in product(range(n), repeat=k)]
    step = 30
    r = len(offsets)*step+20
    scale = 20*r
    U = [scale*i for i in offsets]
    V = [u+step*i for i, u in enumerate(U)]
    templates = [[u+s*v for u in U for v in V] for s in (1, -1)]
    tables = [sorted(x+a for x in ts for a in marks) for ts in templates]
    common = 20*scale*(1+max(offsets))+1
    tables = [[x+common for x in xs] for xs in tables]
    X = 3*common+1
    for table in tables:
        assert len(set(table)) == n**(2*k)*len(marks)
        assert all(X <= 4*x and 2*x <= X and x%2 for x in table)
    a, b = tables
    assert difference(a) == difference(b)
    assert paths(a, 8) == paths(b, 8)
    assert connected(a, r) == connected(b, r)
    for xs, sign in zip(tables, '+-'):
        groups = bursts(xs, r)
        want = Counter({m*len(marks): v for m, v in
                        distribution(n, k, sign).items()})
        assert Counter(map(len, groups)) == want
        assert all(c[-1]-c[0] <= r for c in groups)
        assert all(c[0]-d[-1] > 2*r for c, d in zip(groups[1:], groups))
        adj = Counter(y-x for x, y in zip(xs, xs[1:]))
        # At radius delta-1 all nonadjacent pairs with gap delta already connect.
        assert sum(v for h, v in adj.items() if h <= r) == len(xs)-len(groups)
        for delta in sorted(h for h in adj if h <= r):
            assert connected(xs, delta)[delta]-connected(xs, delta-1)[delta] == adj[delta]
    # Without the small displacement the templates cease to be direct sums.
    plain = [sorted(set(u+s*v for u in U for v in U)) for s in (1, -1)]
    assert len(plain[0]) != len(plain[1])
    return dict(n=n, k=k, marks=marks, X=X, r=r, common_shift=common,
                distinct_differences=len(difference(a)), motifs=len(paths(a, 8)),
                common_connected=len(connected(a, r)),
                no_offset_sizes=list(map(len, plain)),
                plus=clock(a, r), minus=clock(b, r))


def main():
    out = {'finite': [small(3, 1, [0]), small(4, 2, [0]),
                      small(3, 2, [0, 2, 8])], 'product': []}
    for n, k in [(8, 2), (25, 4), (256, 8), (4096, 16)]:
        a, b = [price(distribution(n, k, s)) for s in '+-']
        assert a['close_ordered'] == b['close_ordered']
        assert a['size'] + a['close_ordered'] == (2*n*n-n)**k
        out['product'].append(dict(n=n, k=k, plus=a, minus=b))
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    main()
