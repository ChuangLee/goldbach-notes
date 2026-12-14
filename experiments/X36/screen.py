"""Can a failure even survive as a sublayout of a future sieve?"""
from collections import Counter
from itertools import product
from math import prod

from envelope import read,emit,load,ORDERS
from period import move,images,members

PRIMES=(5,7,11,13,17,19,23,29)
ODD=[[v for v in range(1,96,2) if (v>>1)%16==i and v%3] for i in range(16)]
assert all(len(v)==2 for v in ODD)


def orbit(a,d):
    return sorted({(x,move(d,t)) for x,t in images(a)})


def offers(v,d):
    fixed=[x for i in members(d) for x in ODD[i]]
    single=[ODD[i] for i in members(v^d)]
    return (fixed+list(w) for w in product(*single))


def bound(v,d):
    best=-1
    first=None
    for xs in offers(v,d):
        avoided=[]
        for p in PRIMES:
            residues={a%p for a in xs}
            if len(residues)==p:
                break
            avoided.append(min(set(range(p))-residues))
        if len(avoided)>best:
            best=len(avoided)
            first=[sorted(xs),avoided]
        if best==len(PRIMES):
            break
    return best,first


def cover(targets):
    spectra=[]
    hist=[0]*(len(PRIMES)+1)
    for u,d,m in targets:
        pairs=orbit(u,d)
        assert len(pairs)==m
        counts=Counter()
        top=-1
        for a,b in pairs:
            level,f=bound(a,b)
            if level>top:
                witness=[a,b,*f]
                top=level
            counts[level]+=1
        hist[top]+=m
        spectra.append([u,d,m,top,witness,[counts[j] for j in range(len(hist))]])
    return spectra,hist


def coarse(items):
    # Independent dual test for the first three primes. Enumerate all upper
    # bounds on capacity, using t as the residue of the interval itself.
    from math import gcd
    possible={}
    for t in range(385):
        c=[[a for a in g if gcd(a+96*t,2310)==1] for g in ODD]
        a=sum(1<<i for i,y in enumerate(c) if y)
        b=sum(1<<i for i,y in enumerate(c) if len(y)==2)
        possible.setdefault((a,b),t)
    out=[]
    for u,d,m,level,witness,distribution in items:
        n=0
        for a,b in orbit(u,d):
            t=next((t for (v,z),t in possible.items() if not a&~v and not b&~z),None)
            if t is not None:
                if not n:
                    out.append([u,d,a,b,t])
                n+=1
        assert n==sum(distribution[3:])
    return out


def run():
    items,hist=cover(read('decision')['all_conflicts'])
    seen=coarse(items)
    print('conflicting layouts',hist,seen[:3],flush=True)
    cases,rows=load()
    failures=[]
    for (u,d,n),r in zip(cases,rows):
        chosen='51236' if u.bit_count()==15 else '23156'
        if not all(v>>ORDERS.index(chosen)&1 for v in r):
            failures.append((u,d,n))
    print('failed classes',len(failures),flush=True)
    detail,miss=cover(failures)
    print('word threshold misses',miss,flush=True)
    emit('screen',dict(primes=PRIMES,conflicts=items,counts=hist,wheel=seen,word_failures=detail,lost=miss))


if __name__=='__main__':
    run()
