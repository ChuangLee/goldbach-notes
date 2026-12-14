"""All ordered pairs of disjoint spanning trees on 4 and 5 labelled sites."""
from collections import Counter
from itertools import combinations, product
import json
from chain import HERE, lags


def tree(E,n):
    seen = {0}
    for _ in range(n):
        for i,j in E:
            if i in seen or j in seen:
                seen.update((i,j))
    return len(E)==n-1 and len(seen)==n


def cut(w,E):
    return sum(bool(w[i] and w[j] and w[i]!=w[j]) for i,j in E)


def scalars(words,p):
    def imitate(u,v):
        return next((word for (a,b),word in words.items()
                     if (u*(a-p[0])+v*(b-p[1]))%4==0),None)
    return {f'{u}{v}':imitate(u,v) for u,v in product(range(4),repeat=2)}


def survey(n):
    edges = list(combinations(range(n),2))
    ts = [t for t in combinations(edges,n-1) if tree(t,n)]
    W = list(product(range(4),repeat=n))
    val = {t:bytes(cut(x,t)%4 for x in W) for t in ts}
    g = [x.count(0) for x in W]
    types = Counter()
    pairs = 0
    success = 0
    for A,B in product(ts,repeat=2):
        if set(A)&set(B):
            continue
        pairs += 1
        hist = {}
        for a,b,k in zip(val[A],val[B],g):
            hist[a,b] = hist.get((a,b),0)|(1<<k)
        no = {p:True for p,f in hist.items() if f&1}
        good = False
        for p,f in hist.items():
            if f&1 or not all(scalars(no,p).values()):
                continue
            types[''.join(str(i) for i in range(1,n+1) if f&(1<<i))] += 1
            good = good or f==2
        success += good
    return dict(n=n,trees=len(ts),ordered=pairs,with_exact_one=success,
                scalar_blind_cells_by_G=dict(sorted(types.items())))


def witnesses():
    A,B = json.loads((HERE/'plan.json').read_text())['trees']
    def joint(w):
        return cut(w,A)%4,cut(w,B)%4
    def lags2(w):
        return tuple(v%4 for v in lags(w,2))
    tables = {}
    for name,p,fn in [('tree',(1,3),joint),('chain',(0,2),lags2)]:
        no = {}
        yes = []
        for w in product(range(4),repeat=5):
            s = ''.join(map(str,w))
            if 0 not in w:
                no.setdefault(fn(w),s)
            if fn(w)==p:
                yes.append(s)
        assert p not in no
        mimic = scalars(no,p)
        assert all(mimic.values())
        tables[name] = dict(target=p,no_pair=sorted(no),preimage=yes,mimics=mimic)
    return tables


if __name__=='__main__':
    print(json.dumps(dict(survey=[survey(4),survey(5)],tables=witnesses()),separators=(',',':')))
