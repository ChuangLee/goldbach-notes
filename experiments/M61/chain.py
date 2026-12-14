"""Cross-products at positive lags only. Letters 0=PP, 1=CP, 2=PC, 3=CC."""
from itertools import product
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
POINT = (2,1,1,2)


def lags(w,k):
    return tuple(sum((p&1)*(q>>1) for p,q in zip(w,w[j:])) for j in range(1,k+1))


def feasible(n,a,b):
    return min(a,b)>=0 and a<n and b<=max(0,n-2) and 2*a-b<=n and 2*b-a<n


def construct(n,a,b):
    """Shortest word, then pad with 2. Zero letters attain the lower bound."""
    assert feasible(n,a,b)
    if a>b:
        s = '12'*(a-b-1)+'1'+'3'*b+'2'
    elif a==b:
        s = '11'+'3'*(a-1)+'2' if a else '2'
    elif a==0:
        s = '1'+'03'*(b-1)+'02'
    else:
        d = min(a,b-a)
        s = '1'+'03'*(b-a-d)+'123'*(d-1)+'1'+'3'*(a-d)+'22'
    assert len(s)<=n
    return tuple(map(int,s.rjust(n,'2')))


def optimal(end):
    """Independent dynamic programming. Keep both last left bits and best cost."""
    dp = {(0,0,0,0):0}
    out = []
    for n in range(1,end+1):
        next_dp = {}
        for (u,v,a,b),g in dp.items():
            for x,y in product(range(2),repeat=2):
                new = (v,x,a+v*y,b+u*y)
                next_dp[new] = min(next_dp.get(new,n+1),g+(x==y==0))
        dp = next_dp
        minima = {}
        for (_,_,a,b),g in dp.items():
            minima[a,b] = min(minima.get((a,b),n+1),g)
        assert set(minima)=={(a,b) for a,b in product(range(n),repeat=2) if feasible(n,a,b)}
        for (a,b),g in minima.items():
            w = construct(n,a,b)
            assert len(w)==n and lags(w,2)==(a,b) and w.count(0)==g==max(0,b-2*a)
        out.append([n,len(minima),sum(g>0 for g in minima.values()),max(minima.values())])
    return out


def close(box,alphabet):
    # A suffix of LEFT flags is enough for all future contributions. Prefix
    # zeros here are absent left flags, not PP letters that were counted.
    k = len(box)
    start = ((0,)*k,(0,)*k)
    all_states = {start:''}
    layer = [start]
    first = {}
    sizes = []
    while layer:
        sizes.append(len(layer))
        following = []
        for state in layer:
            suffix,totals = state
            prefix = all_states[state]
            first.setdefault(totals,prefix)
            for x in alphabet:
                updated = tuple(t+(x>>1)*s for t,s in zip(totals,suffix))
                if any(c>cap for c,cap in zip(updated,box)):
                    continue
                new = ((x&1,)+suffix[:-1],updated)
                if new not in all_states:
                    all_states[new] = prefix+str(x)
                    following.append(new)
        layer = following
    return first,sizes


def holes():
    d,layers = close((5,)*4,(1,2,3))
    r,full = close((5,)*4,(0,1,2,3))
    def drop(p,i):
        return p[:i]+p[i+1:]
    def mimic(p,i):
        return min(((len(v),q,v) for q,v in d.items() if drop(q,i)==drop(p,i)),default=None)
    triple = [p for p in sorted(r.keys()-d.keys()) if all(mimic(p,i) for i in range(4))]
    midpoint = [p for p in triple if tuple(2*x for x in p) in d]
    assert midpoint==[POINT]
    twice = tuple(2*x for x in POINT)
    partial,small = close(POINT,(1,2,3))
    assert POINT not in partial
    assert len(d[twice])==10
    return dict(bound=5,no_pair=len(d),free=len(r),layers=layers,free_layers=full,
                proper_subsets=triple,zero_and_double=midpoint,small_box_layers=small,
                first_real=r[POINT],twice_unpaired=d[twice],
                omit=[mimic(POINT,i) for i in range(4)])


if __name__=='__main__':
    print(json.dumps(dict(two=optimal(40),four=holes()),separators=(',',':')))
