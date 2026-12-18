"""Ternary carpet, raster and interleaving. Exact counts for all circular starts."""
from itertools import product
from fractions import Fraction
import json


def index(v):
    return sum(c*3**i for i,c in enumerate(v))


def sweep(hits, period, lifetime):
    hits.sort()
    gaps = [a-b for a,b in zip(hits[1:],hits)] + [period+hits[0]-hits[-1]]
    assert sum(gaps)==period
    live = sum(min(lifetime,g) for g in gaps)
    blocks = [0]*(period//lifetime)
    for t in hits:
        blocks[t//lifetime] += 1
    assert sum(blocks)==len(hits)
    out = dict(hit_starts=live, mean=str(Fraction(lifetime*len(hits), period)),
               conditional_mean=str(Fraction(lifetime*len(hits), live)),
               hit_fraction=str(Fraction(live,period)),
               aligned_histogram={n:blocks.count(n) for n in sorted(set(blocks))})
    if period<=9**4:
        marks = [0]*period
        for i in hits:
            marks[i] = 1
        double=marks+marks
        assert sum(any(double[i:i+lifetime]) for i in range(period))==live
    return out


def scan(k):
    w = 3**k
    order = [[],[]]
    cols, rows = [0]*w, [0]*w
    for pairs in product([(x,y) for x in range(3) for y in range(3) if x!=y], repeat=k):
        x,y = map(index,zip(*pairs))
        cols[x]+=1
        rows[y]+=1
        order[0].append(x+w*y)
        order[1].append(index([d for pair in pairs for d in pair]))
    assert set(cols+rows)=={2**k}
    a,b = [sweep(positions,w*w,w) for positions in order]
    assert a['hit_starts']==w*w and a['mean']==b['mean']==str(2**k)
    assert b['hit_starts']*3**(k//2)<=2*w*w*2**(k//2)
    if k%2==0:
        m = k//2
        assert b['aligned_histogram']=={0:w-6**m,6**m:6**m}
    return dict(k=k, period=w*w, lifetime=w, bright=6**k, raster=a, interleaved=b)


if __name__=='__main__':
    print(json.dumps([scan(k) for k in range(1,8)], indent=1))
