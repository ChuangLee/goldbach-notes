"""Exact finite proof. A simple graph with >=5 nonisolated vertices:
the number of bichromatic edges of a three-colouring (colours may be unused)
misses a residue modulo 4 iff the nonisolated part is complete.
"""
from functools import lru_cache
from itertools import combinations, product
from math import comb
import json


@lru_cache(None)
def pairs(n):
    return tuple(combinations(range(n),2))


def skip_at(p,q,missing):
    """Only vertices here are painted 1 or 2. Everyone else is 0.
    p = their degrees IN THE WHOLE GRAPH modulo 4, q = induced edge bits.
    """
    for rest in product((1,2),repeat=len(p)-1):
        paint = (1,)+rest
        cost = sum(p)-sum(w*(1+(paint[i]==paint[j])) for w,(i,j) in zip(q,pairs(len(p))))
        if cost%4==missing:
            return False
    return True


def extend(old,n,missing,weights=(0,1)):
    # Sort by degree residue; try every new neighbourhood, including the empty one.
    out = set()
    for d,t in old:
        for h in range(d[-1] if d else 0,4):
            if h==missing:
                continue
            p = d+(h,)
            for adjacent in product(weights,repeat=n-1):
                edges = dict(zip(pairs(n-1),t))
                edges.update({(i,n-1):v for i,v in enumerate(adjacent)})
                # Every proper subpattern was tested with the same full degrees.
                if any((p[:i]+p[i+1:],tuple(edges[e] for e in pairs(n) if i not in e))
                       not in old for i in range(n-1)):
                    continue
                q = tuple(edges[e] for e in pairs(n))
                if skip_at(p,q,missing):
                    out.add((p,q))
    return out


def proof():
    result = []
    for missing in (1,2,3):  # a constant colouring always attains 0
        possible = {((),())}
        sizes = []
        end = []
        for n in range(1,7):
            possible = extend(possible,n,missing)
            sizes.append(len(possible))
            if n<5:
                continue
            live = [(p,q) for p,q in sorted(possible)
                    if len({v for e,b in zip(pairs(n),q) if b for v in e})==n]
            assert all(sum(q)==comb(n,2) for p,q in live)
            end.append(dict(n=n,no_isolates=[dict(degrees=p,edges=sum(q)) for p,q in live]))
        result.append(dict(missing=missing,pattern_counts=sizes,terminal=end))
    # If two distinct nonisolated vertices are nonadjacent, include them and
    # a neighbour of each; add edges until 5 or 6 vertices are covered.
    # This would give a noncomplete terminal pattern with no isolated vertex.
    return result


def complete(m):
    # Numbers available to no-pair colours on K_m.
    return {a*b+(m-a-b)*(a+b) for a in range(m+1) for b in range(m-a+1)}


def five():
    by_count = {i:sorted(complete(5-i)) for i in range(6)}
    options = {e:[g for g,values in by_count.items() if e in values]
               for e in sorted(set().union(*by_count.values()))}
    assert options[5]==[1] and options[1]==[3]
    return options


if __name__=='__main__':
    print(json.dumps(dict(patterns=proof(),five=five()),separators=(',',':')))
