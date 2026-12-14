"""Dual/primal certificates for approximation by arbitrary functions reading at most one side per site."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
import json

from chain import flags


def adjacent(x,y):
    d = x^y
    return d!=0 and (d & (d-1))==0


def independent(d):
    # Small k here. A matching below certifies maximal size, independently of this search.
    for size in range(len(d),-1,-1):
        for s in combinations(d,size):
            if all(not adjacent(x,y) for x,y in combinations(s,2)):
                return s


def pair(k,d,feasible,used=0):
    if not d:
        return []
    x = min(d)
    for y in sorted((x^(1<<i) for i in range(k)),key=lambda y:y not in d):
        if used>>y&1 or (x,y) not in feasible or (y,x) not in feasible:
            continue
        rest = pair(k,d-{x,y},feasible,used|(1<<x)|(1<<y))
        if rest is not None:
            candidate = [[x,y]]+rest
            if len(candidate)==len(independent(sorted(d))):
                return candidate
    return None


def choose(x,y,m):
    return (x & ~m) | (y & m)


def price(k,words):
    n = 1<<k
    d = sorted(x for x in range(n) if (x,x) not in words)
    I = independent(d)
    err = Fraction(k,4)-Fraction(len(I),2*n)
    # 4n times the residual, denominator-free. Verify the estimator at every available input.
    def raw(x,y):
        z = sum(choose(x,y,t) in I for t in range(n))
        return n*(k-2*bin(x^y).count('1'))-2*len(I)+4*z
    assert all(abs(raw(x,y))<=4*n*err for x,y in words)
    base = dict(missing=d,independent=I,upper=str(err))
    match = pair(k,set(d),words)
    neg = [(x,n-1-x) for x in range(n)]
    if match is None or any(w not in words for w in neg):
        return dict(base,exact=False)
    swap = {v:x+y-v for x,y in match for v in (x,y)}
    pos = [(x,swap.get(x,x)) for x in range(n)]
    assert len(swap)==2*len(match)==2*len(I)
    assert all(w in words for w in pos+neg)
    for t in range(n):
        assert sorted(choose(x,y,t) for x,y in pos)==list(range(n))
        assert sorted(choose(x,y,t) for x,y in neg)==list(range(n))
    gap = sum(bin(x&y).count('1') for x,y in pos)
    assert Fraction(gap,2*n)==err
    return dict(base,exact=True,matching=match,dual_gap=gap,
                positive=[words[w] for w in pos],negative=[words[w] for w in neg])


def support(ps,N,k,h):
    # All odd starts with every site in the half-open interval.
    lo = N//4
    hi = lo+N//32
    out = {}
    counts = Counter()
    for start in range(lo|1,hi-(k-1)*h,2):
        x = y = 0
        for i in range(k):
            a = start+i*h
            x |= ps[a]<<i
            y |= ps[N-a]<<i
        counts[x,y] += 1
        out.setdefault((x,y),start)
    return out, sum(counts.values())


def observed(ps,N,k,h):
    out, starts = support(ps,N,k,h)
    return dict(N=N,starts=starts,support=len(out),**price(k,out))


def main():
    # Exhaust all possible deleted diagonal sets for k=3.
    hist = Counter()
    for d in range(256):
        cert = price(3,{(x,y):0 for x,y in product(range(8),repeat=2) if x!=y or not (d>>x&1)})
        assert cert['exact']
        hist[cert['upper']] += 1
    ps = flags(2**22+10)
    data = [observed(ps,N,4,210) for N in [*range(2**20,2**20+64,2),2**22,2**22+2]]
    return dict(deletions3=hist,k=4,h=210,exact=sum(r['exact'] for r in data),
                sharp=Counter(r['upper'] for r in data if r['exact']),data=data)


if __name__=='__main__':
    print(json.dumps(main(),separators=(',',':')))
