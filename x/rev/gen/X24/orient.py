"""Signed ownership, exact MaxSAT, and relaxed (unrestricted translate) Jacobsthal profile."""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import gcd,isqrt,prod
from pathlib import Path
import json
import sys

HERE=Path(__file__).resolve().parent


def primes(n):
    return tuple(q for q in range(3,isqrt(n)+1,2) if all(q%p for p in range(3,q,2)))


def clause(n,x,Q):
    return tuple((q,side) for q in Q for side,u in enumerate([x,n-x]) if u%q==0)


@lru_cache(None)
def relaxed(Q,m):
    """Minimum survivors over ANY single residue per prime, including the empty set Q."""
    P=prod(Q)
    a=[int(gcd(i,P)==1) for i in range(P)]
    tally=sum(a[i%P] for i in range(m))
    least=tally
    for i in range(1,P):
        tally+=a[(i+m-1)%P]-a[i-1]
        least=min(least,tally)
    return least


def owner(n,rows,T):
    """Independent literal-by-literal enumeration. A free prime can pay on either side."""
    g=sum(not row for row in rows)
    costs=[]
    for chosen in product(*(r for r in rows if r)):
        cnt=Counter(chosen)
        costs.append(sum(min(cnt[q,0],cnt[q,1]) for q in {q for q,s in chosen}
                         if q not in T and n%q))
    return g,min(costs)


def solve(n,x,m,Q,T):
    """Choose one side per prime outside T, then count the surviving rows."""
    V=tuple(q for q in Q if q not in T)
    xs=range(x,x+2*m,2)
    remain=[y for y in xs if all(y%q and (n-y)%q for q in T)]
    best,sides=min((sum(all((n-y if s else y)%q for q,s in zip(V,bits))
                        for y in remain),bits) for bits in product((0,1),repeat=len(V)))
    # On a class mod P the remaining primes again remove one class each.
    sizes=Counter((y-x)//2%prod(T) for y in remain)
    bound=sum(relaxed(V,b) for b in sizes.values())
    assert bound>=prod(q-2 for q in T)*relaxed(V,m//prod(T))
    return best,bound,sides


def run():
    meta=Counter()
    examples={}
    for n in range(10,289,2):
        Q=primes(n)
        start=isqrt(n)+1+isqrt(n)%2
        xs=list(range(start,n//2+1,2))
        rows=[clause(n,x,Q) for x in xs]
        assert all(bool(r)==any(any(u%k==0 for k in range(2,isqrt(u)+1))
                                for u in (x,n-x)) for x,r in zip(xs,rows))
        if not xs:continue
        for index,x in enumerate(xs):
            # All short blocks, plus a replayable long-window certificate on each N.
            for m in range(1,min(6,len(xs)-index)+1):
                block=rows[index:index+m]
                for T in [()]+[(q,) for q in Q if n%q]:
                    value,lb,sides=solve(n,x,m,Q,T)
                    G,C=owner(n,block,T)
                    assert value==G+C and value>=lb
                    meta['checks']+=1
                    if T:continue
                    meta['blocks']+=1
                    if not G:
                        meta['zero_blocks']+=1
                        if C:meta['zero_with_split']+=1
                    for key,test in [('zero_gap',not G and value>lb),
                                     ('zero_tight',not G and C and value==lb),
                                     ('zero_free',not G and not C and m>=2),
                                     ('two_extra',not G and value>=lb+2),
                                     ('mixed',G and C)]:
                        if test and key not in examples:
                            examples[key]=dict(N=n,x=x,m=m,rows=block,Q=Q,sides=sides,
                                               G=G,C=C,minimum=value,relaxed=lb)
        m=len(xs)
        value,lb,sides=solve(n,start,m,Q,())
        assert value>=lb
        meta['halves']+=1
    print(dict(meta))
    for k,e in examples.items():print(k,e)
    return dict(range=[10,288,2],short=[1,6],counts=dict(meta),first=examples)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('need assertions')
    out=run()
    filename=HERE/'orient.json'
    data=json.dumps(out,separators=(',',':'))+'\n'
    if '--check' in sys.argv:
        assert data==filename.read_text()
    else:
        filename.write_text(data)
