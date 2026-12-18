"""Rate-constrained bellows. Rational paths vs full finite position/last-volume graphs."""
import json
from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import lcm


def optimum(r):
    a = min(Q(3),max(2+r/5, Q(7,4)+r/2))
    z = min(Q(3), 2+6*r/5)
    c = (10-2*a-z)/2
    C = 20+2*c
    assert C == max(21,24-8*r/5,Q(47,2)-r)
    return C,a,z,c


def scc(graph):
    """Strongly connected components by two depth-first traversals."""
    rev,marked,post = defaultdict(list),set(),[]
    for u,ns in graph.items():
        for v in ns:
            rev[v].append(u)
    for root in graph:
        if root in marked:
            continue
        todo = [(root,False)]
        while todo:
            u,done = todo.pop()
            if done:
                post.append(u)
            elif u not in marked:
                marked.add(u)
                todo.append((u,True))
                todo.extend((v,False) for v in graph[u] if v not in marked)
    while post:
        root = post.pop()
        if root in marked:
            todo,component = [root],set()
            marked.remove(root)
            while todo:
                u = todo.pop()
                component.add(u)
                for v in rev[u]:
                    if v in marked:
                        marked.remove(v)
                        todo.append(v)
            if len(component) > 1 or root in graph[root]:
                yield component


def raw(r,C,d):
    """Lattice 1/d. At the low end, enumerate every allowed new volume and direction."""
    R,W = int(r*d),int(C*d)
    assert R == r*d and W == C*d
    graph = {}
    for x in range(W+1):
        for prev in range(1,3*d+1):
            graph[x,prev] = [(y,w) for w in range(max(1,prev-R),min(3*d,prev+R)+1)
                             for y in [x-10*d-w, x+20*d-w] if 0 <= y <= W]
    sizes = Counter()
    for comp in scc(graph):
        if r <= Q(5,2):
            assert len(comp) == 5
            assert all(len(comp.intersection(graph[u])) == 1 for u in comp)
        sizes[len(comp)] += 1
    return sizes


def mesh(r):
    C,a,z,c = optimum(r)
    d = lcm(*(x.denominator for x in (r,C,a,z,c)),6)
    assert not raw(r,C-Q(1,d),d)
    sizes = raw(r,C,d)
    assert sizes
    return dict(rate=str(r), span=str(C), mesh_d=d, cycle_components=sizes)


def check_path(r,words,prev,extra_capacity=0):
    C = optimum(r)[0]+extra_capacity
    x,peak,coords,starts = 0,0,[0],[]
    for word in words:
        starts.append(len(coords)-1)
        assert x == 0 and sum(word) == 10
        for w in word:
            assert 0 < w <= 3 and abs(prev-w) <= r, (prev,w,r)
            prev = w
            first = x+80
            second = first-(75+w)
            assert 0 <= first <= 80+C and 0 <= second <= 80+C
            outcomes = [y for y in (second-15,second+15) if 0 <= y <= C]
            assert len(outcomes) == 1
            x = outcomes[0]
            coords.append(x)
            peak = max(peak,x)
    assert x == 0 and peak == C
    marks = [i for i in range(len(coords)-3) if coords[i+3] > coords[i]]
    assert marks == starts == [i for i in range(len(coords)-1) if coords[i] == 0]
    return marks


def motion(r):
    C,a,z,c = optimum(r)
    base = [a,z,a,c,c]
    check_path(r,[base]*2,c)
    waits = [1,2,1,3,9,27,81,3]
    pieces,entry = [],[]
    if Q(7,6) <= r < Q(5,2):
        e = min(c,3-a,a+r-3)/2
        assert e > 0
        for k in waits:
            entry.append(c+e)
            block = [a+e,3,a-e,c-e]
            if k > 1:
                count = 3*(k-1)
                e /= 3
                block += [e/(count-1)]*(count-1)+[e]
            pieces.append(block + [c+e])
        entry.append(c+e)
    elif r > Q(5,2):
        for k in waits:
            if k == 1:
                pieces.append(base)
            else:
                h = (Q(1,2)+max(0,3-r))/2
                m = 3*(k-1)
                pieces.append([3,3,3,h]+[(1-2*h)/m]*m+[h])
        entry = [pieces[-1][-1]] + [x[-1] for x in pieces]
        check_path(r,pieces*2,entry[0])
    else:
        return None
    markers = check_path(r,pieces,entry[0])
    assert all(entry[j+1] == pieces[j][-1] for j in range(len(pieces)))
    return dict(rate=str(r), markers=markers, first_eight=[str(x) for x in pieces[1]],
                before=[str(x) for x in entry])


def precision(h):
    """Same finite mesh, same eight-beat gaps, followed by five-beat cycles."""
    d = 24 * 3**h
    eta = Q(1,d)
    counts = []
    for r,n in [(Q(7,6), h), (Q(3,2), 2*3**h)]:
        C,a,z,c = optimum(r)
        e = Q(1,4)
        first = c+e
        words = []
        for _ in range(n):
            ep = e/3 if r == Q(7,6) else e-3*eta
            waits = [ep/2,ep/2,ep] if r == Q(7,6) else [eta]*3
            words.append([a+e,3,a-e,c-e] + waits + [c+ep])
            e = ep
        words += [[a+e,3,a-e,c-e,c+e]]*2
        assert all(w >= eta and (w*d).denominator == 1 for word in words for w in word)
        check_path(r,words,first)
        counts.append(n)
    return dict(mesh_d=d, achieved_eights_at_7_6_and_3_2=counts)


def repeat(r,n):
    eta = Q(1,600)
    C,a,z,c = optimum(r)
    delta = (n-5)*eta/2
    head,flank = a-delta/2,c-delta/2
    block = [head,3,head,flank]+[eta]*(n-5)+[flank]
    assert min(block) == eta
    check_path(r,[block]*2,flank,delta)
    return dict(rate=str(r), period=n, floor=str(eta), excess_capacity=str(delta),
                capacity=str(80+C+delta))


def main():
    rates = [Q(t) for t in ('0','1/2','5/6','1','7/6','4/3','3/2','2','9/4','5/2','8/3','3')]
    print(json.dumps(dict(mesh=[mesh(r) for r in rates],
                          paths=[p for r in rates if (p:=motion(r))],
                          precision=[precision(h) for h in [1,3,5,7]],
                          periodic=[repeat(r,n) for r in [Q(7,6),Q(3,2),Q(5,2)]
                                    for n in [8,11,26]]),indent=2))


if __name__ == '__main__':
    main()
