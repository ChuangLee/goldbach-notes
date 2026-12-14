"""Independent finite certificate. Trial divide, enumerate all divisors and residual prefixes."""
from collections import Counter
import json
from itertools import combinations, product
from math import isqrt, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent


def least(v):
    assert v>1
    if v%2==0:
        return 2
    for d in range(3,isqrt(v)+1,2):
        if v%d==0:
            return d
    return v


def subsets(factors):
    for k in range(len(factors)+1):
        for chosen in combinations(range(len(factors)),k):
            yield prod(factors[i] for i in chosen), tuple(p for i,p in enumerate(factors) if i not in chosen)


def prefix_cost(fixed,axes,r):
    # q_i(0) below means the smaller entry, regardless of the binary table label.
    q = sorted(min(a) for a in axes)
    if not 0<=r<=len(q):
        raise ValueError('prefix length')
    return min(prod(q),prod(fixed)*prod(q[:len(q)-r]))


def report():
    cube = json.loads((HERE/'frozen.json').read_text())
    shift = json.loads((HERE/'shift.json').read_text())
    old = json.loads((HERE.parent/'X26/readout.json').read_text())['programs'][-1]
    code = old['signatures']['1']
    N = shift['N']
    D = isqrt(N)
    assert N%2==0 and D==isqrt(N+2) and cube['lo']<=N<=cube['hi']
    assert code['m']==cube['modulus']==515
    def read(d):
        return int(d%code['m'] in code['g'])
    fixed = [3,11,cube['b']]
    axes = cube['pairs']
    factors = fixed+sum(axes,[])
    assert len(set(factors))==9 and all(least(x)==x for x in factors)
    assert max(fixed)<min(axes[0]) and all(max(x)<min(y) for x,y in zip(axes,axes[1:]))
    rows = []
    cells = [Counter() for _ in range(4)]
    pairs = Counter()
    histogram = Counter()
    seen = set()
    for xs in product(*axes):
        fs = sorted(fixed+list(xs))
        n = prod(fs)
        assert n not in seen
        seen.add(n)
        color = sum(x==axis[1] for x,axis in zip(xs,axes))%2
        assert [n,color] in cube['rows']
        p = [N-n,N+2-n]
        div = list(map(least,p))
        assert all(N+2*i<4*v and 3*v<=N+2*i for i,v in enumerate(p))
        assert [int(f!=v) for f,v in zip(div,p)]==[color,1-color]
        assert min(div)>shift['rough']
        for d,rest in subsets(fs):
            for r,c in enumerate(cells):
                c[d,rest[:r]] += 1-2*color
        reads = []
        for a in (3,11,33):
            count = 0
            for d,rest in subsets([f for f in fs if a%f]):
                e = prod(rest)
                if d<=e<=D:
                    assert d*e*a==n
                    assert read(d)^read(e)==color
                    for t in (d,e):
                        pairs[a,t] += 1-2*color
                    reads.append([a,d,e])
                    histogram[a,read(d),read(e)] += 1
                    count += 1
            assert count==3
        rows.append(dict(n=n,p=p,least=div,z=color,reads=reads))
    assert not any(pairs.values())
    assert len(seen)==len(cube['rows'])==8
    # Across all words *and* the four locked masks the cutoff never crosses a divisor.
    lo,hi = isqrt(cube['lo']),isqrt(cube['hi']+2)
    ds = {d for d,_ in cells[0]}
    assert not any(lo<d<=hi for d in ds)
    gap = [max(d for d in ds if d<=lo),lo,hi,min(d for d in ds if d>hi)]
    cost = []
    for r,c in enumerate(cells):
        first = min(d for (d,_),value in c.items() if value)
        assert first==prefix_cost(fixed,axes,r)
        cost.append(dict(r=r,first=first,at_sqrt=sum(d<=D for d,_ in c),
                         unequal_at_sqrt=sum(d<=D and value!=0 for (d,_),value in c.items())))
    assert all(t['first']>D for t in cost[:3])
    anchor = [(t-3,least(t-3)) for t in (N,N+2)]
    assert [a==b for a,b in anchor]==[True,False]
    return dict(N=N,bound=D,gap=gap,anchor3=anchor,cost=cost,endpoint_cells=len(pairs),
                histogram=[[*k,v] for k,v in sorted(histogram.items())],
                rows=sorted(rows,key=lambda t:t['n']))


if __name__=='__main__':
    print(json.dumps(report(),separators=(',',':')))
