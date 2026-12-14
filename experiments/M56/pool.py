"""Keep the same 30 disjoint rows. Change only the order of pooling and relabelling."""
from itertools import product, permutations
from pathlib import Path
import json
import ring
from five import relabel


def price():
    # L,R,D are unit vectors. P and its relabellings have two +1 and one -1.
    letters = sorted(set(permutations((1,1,-1))) | set(permutations((1,0,0))))
    c = ring.ternary(ring.IDENTITY)
    maxima = [-100]*5
    for w in product(letters,repeat=4):
        p = sum(-1 in a for a in w)
        score = sum(c[9*i+3*a+b]*w[i][a]*w[(i+1)%4][b]
                    for i,a,b in product(range(4),range(3),range(3)))
        maxima[p] = max(maxima[p],score-2)
    assert all(x<=3*j for j,x in enumerate(maxima))
    return maxima


def couplings(r,s):
    # All small 3 x 3 tables with row sums r and column sums s.
    def fill(rows,margin):
        if len(rows)==2:
            yield tuple(rows+[margin])
            return
        for a in product(*(range(k+1) for k in margin)):
            if sum(a)==r[len(rows)]:
                yield from fill(rows+[a],tuple(u-v for u,v in zip(margin,a)))
    assert sum(r)==sum(s)
    yield from fill([],s)


def diagonal_options(left,right):
    # Condition on the middle vertex b, keep one path lift per possible 02 diagonal.
    states = {(0,)*9: []}
    for b in range(3):
        step = {}
        for t in couplings(left[b::3],right[3*b:3*b+3]):
            arcs = [(a,b,c) for a,c in product(range(3),repeat=2) for _ in range(t[a][c])]
            for d,rows in states.items():
                key = tuple(x+y for x,y in zip(d,ring.flat(t)))
                if key not in step:
                    step[key] = rows+arcs
        states = step
    return states


def fill_cycle(edges):
    ring.check_tables(edges)
    def transpose(r):
        return [r[3*j+i] for i,j in product(range(3),repeat=2)]
    left = diagonal_options(edges[0],edges[1])
    right = diagonal_options(transpose(edges[3]),transpose(edges[2]))
    common = left.keys() & right.keys()
    if not common:
        return None
    d = min(common)
    bins = {(a,c):[] for a,c in product(range(3),repeat=2)}
    for a,b,c in right[d]:
        bins[a,c].append(b)
    rows = [(a,b,c,bins[a,c].pop()) for a,b,c in left[d]]
    assert ring.flat(ring.edge_counts(rows,3))==ring.flat(edges)
    return [''.join(ring.ALPH[v] for v in row) for row in rows]


def pool(rec):
    n = rec['N']
    rows = [row for h in rec['hits'] for row in h['rows']]
    assert len(set(ring.flat(rows)))==len(rows)*4
    raw = ring.inverse(ring.raw_tables(n,rows))
    filling = fill_cycle(raw)
    assert filling is not None
    # Freeze the same relabelling at both ends incident to each vertex in a block.
    oriented = [relabel(ring.inverse(ring.raw_tables(n,h['rows'])),h['permutation'])
                for h in rec['hits']]
    aligned = [[sum(col) for col in zip(*edge)] for edge in zip(*oriented)]
    m = ring.check_tables(aligned)
    score = ring.dot(ring.flat(aligned),ring.ternary(ring.IDENTITY))
    cut = max(ring.dot(ring.flat(aligned),ring.chsh(p,s)) for p in ring.CODES for s in ring.SIGNS)
    before = max(ring.dot(ring.flat(raw),ring.ternary(p)) for p in ring.PERMS)
    bound = (score-2*m+2)//3
    actual = sorted(x for x in ring.flat(rows) if ring.prime(x) and ring.prime(n-x))
    assert cut<=0 and bound==len(actual)
    return dict(N=n,rows=m,limit=2*m,max_excess_by_pairs=price(),before=raw,before_max=before,
                before_lift=filling,after=aligned,after_I3=score,after_chsh_excess=cut,
                forced=bound,actual=actual)


if __name__=='__main__':
    data = json.loads(Path(__file__).with_name('scan.json').read_text())
    print(json.dumps(pool(data[-1]),separators=(',',':')))
