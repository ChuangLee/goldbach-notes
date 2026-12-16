"""Two batches at k=d+1. Exact fractions, no simulation.
python3 -B two.py          # replay two.json
python3 -B two.py 5 17     # new d, m
python3 -B two.py --write  # regenerate the record
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, prod
from pathlib import Path
import json
import sys


def phi(d, lam):
    return sum(comb(d, j) * abs(1-j*lam) for j in range(d+1))


def tensor_tv(q, m):
    # The signed log-likelihood walk. For m=2 both measures coincide.
    step = {1:m-1, 0:m-2, -1:1}
    walk = {0:1}
    for _ in range(q):
        nxt = Counter()
        for s, n in walk.items():
            for delta, w in step.items():
                nxt[s+delta] += n*w
        walk = nxt
    return Q(sum(n*((s>0)-(s<0)) for s,n in walk.items()), (2*(m-1))**q)


def direct(q, m):
    # Enumerate the q visible symbols. Words 00...0 and 11...1.
    size = sum(max((m-1)**x.count(0), (m-1)**x.count(1))
               for x in product(range(m), repeat=q))
    return Q(size, (m-1)**q)


def envelope(d, L):
    # Check every breakpoint, plus every crossing of the two lines in a piece.
    points = [Q(0)] + [Q(1,j) for j in range(d,0,-1)]
    candidates = set(points)
    for x,y in zip(points, points[1:]):
        a,b = phi(d,x)-L*x, phi(d,y)-L*y
        if a*b<0:
            candidates.add(x+(y-x)*a/(a-b))
    return min(max(phi(d,x), L*x) for x in candidates)


def evaluate(d, m):
    assert d>=1 and m>=2
    C,r = comb(d,d//2), d//2+1
    T = tensor_tv(d-1,m)
    L = 2**(d-1)*(1+T)
    if d==3 and m>=5:
        lam = 6/(6+L)
    elif d==5 and m>=17:
        lam = 20/(30+L)
    else:
        lam = Q(1,r)
    first, second = phi(d,lam), L*lam
    D = max(first,second)
    assert D == envelope(d,L) and d*lam<=m
    assert (D>C) == ((d==3 and m>=5) or (d==5 and m>=17))
    assert all(Q(m**h,comb(h,h//2))<=m**d/D for h in range(d))
    check = m**(d-1)<=200000
    if check:
        assert direct(d-1,m)==L
    return dict(d=d,m=m,k=d+1,T=str(T),L=str(L),C=C,D=str(D),
                original_lambda=str(Q(1,r)),original_F=str(max(C,L/r)/m**d),
                optimal_lambda=str(lam),each_I=str(lam/m),none=str(1-d*lam/m),
                all_X_one_Y=str(first/m**d),omit_X_two_Y=str(second/m**d),
                F=str(D/m**d),A_two="1",ratio=str(m**d/D),
                ratio_over_full_limit=str(C/D),enumerated_words=check)


def check_small(d,m):
    # Independent check: enumerate complete tables with integer multiplicities,
    # then project to every fixed subset of at most d+1 distinct addresses.
    lam = Q(evaluate(d,m)["optimal_lambda"])
    p = lam/m
    words = list(product(range(m), repeat=d))
    one = []
    for x in range(m):
        for j in range(m):
            if j==x:
                continue
            for signs in product((-1,1), repeat=m-2):
                rest = iter(signs)
                one.append((x,tuple(1 if i==x else -1 if i==j else next(rest)
                                    for i in range(m))))
    rows = Counter()
    masses = [p.numerator]*d+[p.denominator-d*p.numerator]
    for state in product(one, repeat=d):
        x,z = zip(*state)
        for omitted,w in enumerate(masses):
            ys = tuple(prod(z[i][v[i]] for i in range(d) if i!=omitted) for v in words)
            assert ys[words.index(x)]==1
            for secret in (1,-1):
                rows[x+tuple(secret*y for y in ys)] += w*secret
    def tv(indices):
        delta = Counter()
        for row,w in rows.items():
            delta[tuple(row[i] for i in indices)] += w
        return Q(sum(map(abs,delta.values())),2*p.denominator*len(one)**d)
    fixed = [max(map(tv,combinations(range(d+m**d),h))) for h in range(1,d+2)]
    assert not any(fixed[:d-1]) and fixed[d-1]>0
    assert fixed[-1]==Q(evaluate(d,m)["F"])
    return dict(d=d,m=m,all_fixed=list(map(str,fixed)))


def record():
    boundary = [(3,4),(3,5),(5,16),(5,17)]
    more = [(1,7),(2,3),(3,2),(3,11),(4,13),(5,3),(5,19),(6,6),(7,4),(9,23)]
    return dict(boundary=[evaluate(*x) for x in boundary],
                transfer=[evaluate(*x) for x in more],
                exhaustive=[check_small(*x) for x in [(1,4),(2,3),(3,2)]])


if __name__=="__main__":
    args = sys.argv[1:]
    if len(args)==2:
        print(json.dumps(evaluate(*map(int,args)),indent=2))
    else:
        assert args in ([],["--write"])
        path = Path(__file__).with_suffix(".json")
        result = record()
        if args:
            path.write_text(json.dumps(result,indent=2)+"\n")
        else:
            assert result==json.loads(path.read_text())
        for row in result["boundary"]:
            print(*(row[k] for k in ("d","m","C","D","optimal_lambda","F")))
        print("two-batch checks passed")
