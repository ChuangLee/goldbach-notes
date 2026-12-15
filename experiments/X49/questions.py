"""Generate targeted failures and replay the batched queries on actual columns.

Identifiers are bit masks. The ordinary decision problem sees *only* the
response to the query. Knowing the input makes direct determinant tests
possible and is used here only to check the decision problem's truth.
"""
from collections import Counter
from functools import reduce
from itertools import combinations
from operator import xor
from pathlib import Path
from random import Random
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
from amplify import solve


def elements(mask):
    return [i for i in range(mask.bit_length()) if mask & 1<<i]


def bits(n):
    return [s for s in range(1<<n) if s.bit_count()>=3 and s.bit_count()%2]


def pack(n,group):
    if (not group or len(set(group))!=len(group) or
        any(x<=0 or x>=1<<n or x.bit_count()<3 or x.bit_count()%2==0 for x in group) or
        any((x^y).bit_count()!=2 for x,y in combinations(group,2))):
        raise ValueError('expected a nonempty distance-two clique of odd masks')
    c = [sum((x>>i)&1 for x in group) for i in range(n)]
    return dict(bits=sorted(group),r=(sum(c)-len(group))//2,capacities=c)


def hamming(n):
    """Partition odd masks via extended Hamming centers, drop singletons."""
    if n<4 or n & (n-1):
        raise ValueError('length must be a power of two >= 4')
    stars = {}
    for x in bits(n):
        syndrome = reduce(xor,elements(x))
        center = x ^ (1<<syndrome)
        stars.setdefault(center,[]).append(x)
    return [pack(n,g) for _,g in sorted(stars.items())]


def low_peak():
    """Match 3-sets to containing 5-sets. Each 7-set gets its own query."""
    left,right,end = ([x for x in bits(8) if x.bit_count()==k] for k in (3,5,7))
    occupied = {}

    def place(x,visited):
        for y in right:
            if y in visited or x & y != x:
                continue
            visited.add(y)
            if y not in occupied or place(occupied[y],visited):
                occupied[y] = x
                return True
        return False

    for x in left:
        assert place(x,set())
    return ([pack(8,[x,y]) for y,x in sorted(occupied.items())]+
            [pack(8,[x]) for x in end])


def price(n,queries):
    assert sorted(x for c in queries for x in c['bits'])==bits(n)
    c = [a['capacities'] for a in queries]
    return dict(queries=len(c),stripes=sum(g['r'] for g in queries),
                peak=max(g['r'] for g in queries),
                total=sum(map(sum,c)),peak_total=max(map(sum,c)),
                helper=[sum(a) for a in zip(*c)])


def det(rows,q):
    # Integer elimination over a prime field, independent of the lift engine.
    a = [r[:] for r in rows]
    prod = 1
    for j in range(len(a)):
        i = next((i for i in range(j,len(a)) if a[i][j] % q),None)
        if i is None:
            return 0
        if i != j:
            a[i],a[j] = a[j],a[i]
            prod = -prod
        pivot = a[j][j] % q
        prod = prod*pivot % q
        c = pow(pivot,-1,q)
        for k in range(j+1,len(a)):
            u = a[k][j]*c % q
            for t in range(j+1,len(a)):
                a[k][t] = (a[k][t]-u*a[j][t]) % q
    return prod


def delta(g,S,q):
    s = (S.bit_count()-1)//2
    return det([[pow(i,j,q) for j in range(s+1)]+[g[i]*pow(i,j,q) % q for j in range(s)]
                for i in elements(S)],q)


def failures(g,q):
    return [S for S in bits(len(g)) if not delta(g,S,q)]


def make(n,q,seed=49):
    random = Random(seed)
    examples = []
    for S in [0]+bits(n):
        for _ in range(10000):
            g = [random.randrange(q) for _ in range(n)]
            if S:
                i = elements(S)[0]
                g[i] = 0
                b = delta(g,S,q)
                g[i] = 1
                a = (delta(g,S,q)-b)%q
                if not a:
                    continue
                g[i] = -b*pow(a,-1,q)%q
            if failures(g,q)==([S] if S else []):
                examples.append(dict(values=g,missing=([S] if S else [])))
                break
        else:
            raise ArithmeticError('could not construct a specified defect')
    # Include actual simultaneous defects. Exclude the all-linear case, which
    # would not have three-row rank.
    for g in ([pow(i,2,q) for i in range(n)], [pow(i,3,q) for i in range(n)],
              [int(i==n-1) for i in range(n)]):
        bad = failures(g,q)
        assert len(bad)>1 and any(x.bit_count()==3 and x not in bad for x in bits(n))
        examples.append(dict(values=g,missing=bad))
    return examples


def ask(g,q,c):
    # No use of the list of missing bases or the proposed clique.
    task = dict(q=q,columns=[[1,i,z] for i,z in enumerate(g)],
                target=[0,0,1],r=c['r'],capacities=c['capacities'])
    return solve(task)['allocation']['feasible']


def run(n=8,q=257):
    stars = hamming(n)
    restricted = low_peak()
    individual = [pack(n,[s]) for s in bits(n)]
    plans = dict(one=price(n,individual),hamming=price(n,stars),
                 peak3=price(n,restricted))
    assert [a['queries'] for a in plans.values()]==[120,15,64]
    assert all((a['stripes'],a['total'],a['helper'])==(192,504,[63]*8)
               for a in plans.values())
    # Four odd masks over three varying positions, no common even center.
    tetra = [pack(n,[7,31,47,55]),pack(n,[248,224,208,200])]
    assert not any(all((c^x).bit_count()==1 for x in line['bits'])
                   for line in tetra for c in range(1<<n))
    cases = make(n,q)
    checked = Counter()
    for i,case in enumerate(cases):
        g,missing = case['values'],case['missing']
        for label,plan in [('hamming',stars),('peak3',restricted),('tetra',tetra)]:
            for j,c in enumerate(plan):
                # All pooled cells on the good and multi-fault worlds.
                # On single defects, all stars plus the complete collection
                # of critical queries, tetrahedra and a rotating control.
                if (i and len(missing)==1 and label=='peak3' and
                    not set(missing)&set(c['bits']) and j!=i%len(plan)):
                    continue
                expected = not (set(missing)&set(c['bits']))
                ans = ask(g,q,c)
                assert ans==expected, (i,label,c,missing)
                checked[label]+=1
        if i % 16 == 0:
            print(i,dict(checked),flush=True)
    return dict(n=n,q=q,slopes=list(range(n)),cases=cases,prices=plans,checked=dict(checked),
                hamming=stars,peak3=restricted,exceptional=tetra)


if __name__ == '__main__':
    out = run()
    path = HERE/'cases.json'
    raw = json.dumps(out,separators=(',',':'))+'\n'
    if '--check' in sys.argv:
        assert path.read_text()==raw
    else:
        path.write_text(raw)
    print(out['checked'],out['prices'])
