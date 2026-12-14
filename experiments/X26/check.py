"""Independent check of all three orientations with graph propagation."""
from collections import defaultdict
import json
from math import isqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import weave


def oracle(edges, colors, m):
    graph = defaultdict(list)
    for _,i,d,e in edges:
        graph[d%m].append((e%m,colors[i]))
        graph[e%m].append((d%m,colors[i]))
    assigned = {}
    for u in graph:
        if u in assigned:
            continue
        assigned[u] = 0
        stack = [u]
        while stack:
            v = stack.pop()
            for w,c in graph[v]:
                if w not in assigned:
                    assigned[w] = assigned[v]^c
                    stack.append(w)
                elif assigned[w]^assigned[v]!=c:
                    return False
    return True


def girth(edges, m):
    # Independent parity check by ordinary BFS and same-level chords.
    graph = defaultdict(set)
    for _,_,d,e in edges:
        graph[d%m].add(e%m)
        graph[e%m].add(d%m)
    best = None
    for v in graph:
        dist = {v:0}
        queue = [v]
        for x in queue:
            for y in graph[x]:
                if y not in dist:
                    dist[y]=dist[x]+1
                    queue.append(y)
                elif dist[y]==dist[x]:
                    length = 2*dist[x]+1
                    if best is None or length<best:
                        best = length
    return best


def prime(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))


def run():
    data = json.loads((HERE/'rows.json').read_text())
    # No N, primality, permutation or column labels enter synthesis.
    words = [a+'/%1..600/^' for a in ('1','3','11','33','3&11','3&33','11&33','3&11&33')]
    words += ['3&11&33/%1..600/^7']
    results = [weave.synthesize(data,w,True) for w in words]
    assert all(map(weave.verify,results))
    source = json.loads((HERE.parent/'M53/trade.json').read_text())
    rows = data['rows']
    assert rows==sorted(t['n'] for t in source['rows'])
    assert isqrt(source['N'])==data['bound']
    colors = [int(not prime(source['N']-n)) for n in rows]
    assert sum(colors)==12 and colors[0]==1
    for r in results:
        if 'unsupported' in r:
            assert r['word']==words[0] and len(r['unsupported']['absent'])==6
            continue
        factors, moduli, minimum = weave.parse(r['word'])
        # Enumerate independently by generating divisors from the factorization.
        edges = []
        for a in factors:
            for i,n in enumerate(rows):
                divs = [1]
                for p in source['S']+next(t['q'] for t in source['rows'] if t['n']==n):
                    divs += [p*u for u in divs]
                w = n//a
                edges += [(a,i,d,w//d) for d in divs if w%d==0 and d<=w//d<=data['bound']]
        assert sorted(edges)==sorted(weave.pairs(rows,data['bound'],factors))
        assert r['blind_free']==1
        for a in factors:
            for d in {v for b,_,x,y in edges if b==a for v in (x,y)}:
                assert sorted(colors[i] for b,i,x,y in edges if b==a and d in (x,y))==[0,1]
        first = {}
        for m in moduli:
            positive = oracle(edges,colors,m)
            negative = oracle(edges,[1-c for c in colors],m)
            if not (positive or negative):
                assert str(m) in r['witnesses']
                continue
            odd = girth(edges,m)
            if odd and odd<minimum:
                assert str(m) in r['short']
                continue
            assert (positive and negative)==(odd is None)
            label = 'both' if positive and negative else str(int(positive))
            first.setdefault(label,m)
            if len(first)==3:
                break
        assert first=={k:v['m'] for k,v in r['signatures'].items()}
        assert len(first)==3
        r['odd_girth'] = {k:girth(edges,m) for k,m in first.items()}
        for k,v in r['signatures'].items():
            if k!='both':
                assert all((i in v['ones'])==(c==int(k)) for i,c in enumerate(colors))
        del r['witnesses']  # reproducible with --trace
        for k in ('rows','bound','first','forced'):
            del r[k]
    return dict(N=source['N'],ordered_by='ascending n', composite=[i for i,c in enumerate(colors) if c],
                programs=results)


if __name__=='__main__':
    print(json.dumps(run(),separators=(',',':')))
