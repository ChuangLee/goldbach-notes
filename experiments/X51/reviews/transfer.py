"""Public X51 transfer interface. Pure Python, no key, no fitted choices."""
from itertools import combinations, permutations
from functools import lru_cache
from math import isqrt, prod
from collections import Counter

SPECS = {
    "shape": dict(L=24, K=5, m=4),
    "shape-next": dict(L=37, K=6, m=5),
    "address": dict(L=14, N=262144, m=4),
    "address-next": dict(L=18, N=1048578, m=5),
}

def lengths(L,K,a=1):
    if K<1 or L<a:
        return
    yield (L,)
    for i in range(a,(L+1)//2):
        for tail in lengths(L-i,K-1,i+1):
            yield (i,)+tail

def addresses(n):
    P=bytearray([1])*(n+1)
    P[:2]=bytes(2)
    for p in range(2,isqrt(n)+1):
        if P[p]:
            P[p*p::p]=bytes((n-p*p)//p+1)
    primes=[i for i in range(2,isqrt(n)+1) if P[i]]
    for p in range(n//4+1,n//3+1):
        if not P[p]:
            continue
        z=n-p
        a=[]
        bad=False
        for q in primes:
            if q*q>z:
                break
            if z%q==0:
                z//=q
                if z%q==0:
                    bad=True
                    break
                a.append(q)
        if bad:
            continue
        if z>1:
            a.append(z)
        assert prod(a)==n-p and all(P[t] for t in a)
        yield p,tuple(a)

@lru_cache(None)
def powers(m):
    out=[]
    def rec(r,a,s):
        if r==0:
            out.append(s)
        for i in range(a,r+1):
            rec(r-i,i,s+(i,))
    for j in range(1,m+1):
        rec(j,1,())
    return tuple(out)

def labels(case):
    return ['P' + ''.join(map(str,t)) for t in powers(SPECS[case]['m'])]+['allRight','allThird','least','leastRight']

def source(case):
    """Return identifier -> row, plus the ordered list of calibration IDs."""
    spec=SPECS[case]
    L=spec['L']
    if 'N' not in spec:
        rows={','.join(map(str,r)):r for r in lengths(L,spec['K'])}
        base=sorted((k for k,r in rows.items() if len(r)<=2),key=lambda t:(len(rows[t]),rows[t]))
    else:
        rows={str(p):r for p,r in addresses(spec['N'])}
        first={}
        R=2**(L//2)
        for key,r in rows.items():
            d=prod(r[:-1])
            if r[-1]>=R and d<R:
                first.setdefault(d,key)
        base=[first[d] for d in sorted(first)]
    return rows,base

def cells(case,r):
    spec=SPECS[case]
    L=spec['L']
    real='N' in spec
    u=(lambda d:d.bit_length()-1) if real else (lambda d:d)
    for j in range(len(r)+1):
        for D in combinations(r,j):
            d=prod(D) if real else sum(D)
            if 2*u(d)<L:
                yield D,d,u(d),(-1)**j,tuple(u(x) for x in D)

def inspect(case,r):
    """Cost and ordinary signed divisor counts. No unknown outputs."""
    profile=Counter()
    cost=0
    for D,d,u,sign,X in cells(case,r):
        profile[d]+=sign
        cost+=1
    return cost,{k:v for k,v in profile.items() if v}

def marks(case,r):
    """Evaluate the public menu, not the responses of any hidden program."""
    L=SPECS[case]['L']
    def right(x):
        return 2*x>=L or 2*(L-2*x)**2<L**2
    tags=powers(SPECS[case]['m'])
    w=[0]*(len(tags)+4)
    for D,d,u,sign,X in cells(case,r):
        if not D:
            continue
        c=-sign*(L-2*u)**2
        for i,t in enumerate(tags):
            if len(t)<=len(D):
                w[i]+=c*sum(prod(x**a for x,a in zip(B,t)) for B in permutations(X,len(t)))
        w[-4]+=c*sum(x for x in X if right(x))
        w[-3]+=c*sum(x for x in X if 3*x>L)
        if D[0]==r[0]:
            w[-2]+=c*X[0]
            if right(X[0]):
                w[-1]+=c*X[0]
    return w

def baseline(case):
    rows,base=source(case)
    costs={key:inspect(case,r)[0] for key,r in rows.items()}
    paid=set(rows)-set(base)
    return dict(rows=len(rows),calibration=len(base),calibration_cost=sum(costs[k] for k in base),
                by_layer=[[j,sum(len(r)==j for r in rows.values())] for j in sorted(set(map(len,rows.values())))],
                exhaustive=[len(paid),sum(costs[k] for k in paid)])

if __name__=='__main__':
    for case in SPECS:
        print(case,baseline(case))

