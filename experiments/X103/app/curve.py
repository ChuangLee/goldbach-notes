"""Move a protected cell with a bound on total variation and per-address changes.

Signed flow per aggregated pair. Bellman-Ford on the residual graph accounts
for cancellation before buying the opposite direction. All calculations exact.
"""
from collections import Counter
from fractions import Fraction
from itertools import product
import json
from app import sieve, rows, recode, histogram, margins, SRC, DST, solve


def residual(data, x):
    for (i, j), count in data.items():
        if i == j == 0:
            continue
        a, b = (0,i), (1,j)
        v = x[i,j]
        assert -count <= v <= count
        if v < count:
            yield (a,b,-1,-v) if v < 0 else (a,b,1,count-v)
        if v > -count:
            yield (b,a,-1,v) if v > 0 else (b,a,1,count+v)


def shortest(data, x):
    arcs = list(residual(data, x))
    seen = {SRC:0}
    prev = {}
    vertices = {a for u,v,_,_ in arcs for a in (u,v)}
    for _ in range(len(vertices)+1):
        done = True
        for a,b,d,c in arcs:
            if a in seen and (b not in seen or seen[a]+d < seen[b]):
                seen[b] = seen[a]+d
                prev[b] = (a,d,c)
                done = False
        if done:
            break
    else:
        raise AssertionError("negative residual cycle")
    if DST not in seen:
        return []
    path = []
    v = DST
    while v != SRC:
        u,d,c = prev[v]
        path.append((u,v,d,c))
        v = u
        assert len(path) <= len(vertices)
    return path[::-1]


def curve(data, witness=False):
    """Knots [removed mass, min L1 incl. protected cell]. Unit cap either way."""
    mass = data[0,0]
    q = cost = 0
    old = -1
    x = Counter()
    costs = [[0,0]]
    paths = []
    while q < mass:
        path = shortest(data, x)
        if not path:
            break
        slope = 1 + sum(d for a,b,d,c in path)
        assert slope >= old and slope >= 4 and not slope % 2
        k = min(mass-q, min(c for a,b,d,c in path))
        for (u,i),(v,j),d,c in path:
            if u == 0:
                x[i,j] += k
            else:
                x[j,i] -= k
        q += k
        cost += slope*k
        x[0,0] = -q
        assert margins(x) == (Counter(),Counter()) or all(
            not any(t.values()) for t in margins(x))
        assert cost == sum(abs(v) for v in x.values())
        if old == slope:
            costs.pop()
        costs.append([q,cost])
        old = slope
        if witness:
            paths.append([k,slope,[[a[1],b[1],d] for a,b,d,c in path]])
    assert min(mass,solve(data)[0]) == q
    return (costs,paths) if witness else costs


def value(knots, b):
    for (u,s),(v,t) in zip(knots,knots[1:]):
        if b <= t:
            return u+Fraction((b-s)*(v-u),t-s)
    return Fraction(knots[-1][0])


def integral(knots):
    return [c+(j-u)*(d-c)//(v-u) for (u,c),(v,d) in zip(knots,knots[1:])
            for j in range(u+1,v+1)]


def brute():
    # Every 2 x 3 table with entries 0..2. Enumerate all balanced signed changes
    # by the upper row of the balanced 2 x 3 change table.
    for cells in product(range(3),repeat=6):
        d = Counter(dict(zip(product(range(2),range(3)),cells)))
        best = {}
        for a,b in product(range(3),range(-2,3)):
            if all(abs(v)<=min(cells[j],cells[3+j]) for j,v in enumerate((-a,b,a-b))):
                best[a] = min(best.get(a,100),2*(a+abs(b)+abs(a-b)))
        assert integral(curve(d)) == [best[i] for i in range(1,len(best))]
    return 3**6


def run():
    out = {}
    # Same extremal slope and endpoint amount, different price in between.
    for name,data in {
        'reroute':Counter({(0,0):2,(0,1):1,(1,1):1,(1,0):1,
                          (0,2):1,(2,2):1,(2,3):1,(1,3):1,
                          (3,1):1,(3,4):1,(4,4):1,(4,0):1}),
        'direct':Counter({(0,0):2,(0,1):1,(1,1):1,(1,0):1,
                          (0,2):1,(2,2):1,(2,0):1})
    }.items():
        out[name] = curve(data, True)
    assert out['reroute'][0] == [[0,0],[1,4],[2,12]]
    assert out['direct'][0] == [[0,0],[2,8]]
    assert any(d<0 for k,slope,path in out['reroute'][1] for i,j,d in path)
    f = sieve(67582)
    for n in [6000,58120]:
        sample = rows(n, f)
        c = {}
        for mode in ['coarse','left','right','full']:
            ct = histogram(recode(sample,mode))
            knots,paths = curve(ct,True)
            c[mode] = dict(knots=knots,at2=str(value(knots,2)),half=str(value(knots,len(sample)//2)),
                           initial=paths[0],cancel=sum(k for k,s,path in paths if any(d<0 for i,j,d in path)))
        out[str(n)] = c
    out['brute_tables'] = brute()
    return out


if __name__ == '__main__':
    print(json.dumps(run(),sort_keys=True))
