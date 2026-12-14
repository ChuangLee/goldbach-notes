"""One ordered four-core trade, all primality decisions by trial division."""
from itertools import combinations, permutations
from math import prod, isqrt
from collections import Counter
import json
N=1578082940
S=[3,11]
Q=[[37,41,47,43],[53,59,67,61],[71,79,89,83],[149,163,191,179]]

def factor(u):
    for i in range(2,isqrt(u)+1):
        if u%i==0:
            return [i]+factor(u//i)
    return [u] if u>1 else []

def parity(b):
    return sum(x>y for i,x in enumerate(b) for y in b[i+1:])%2

def verify(N,S,Q):
    a=S+sum(Q,[])
    assert N%2==0 and len(a)==len(set(a)) and all(factor(t)==[t] for t in a)
    assert max(S)<min(Q[0]) and all(max(v)<min(w) for v,w in zip(Q,Q[1:]))
    rows=[]
    c=Counter()
    for b in permutations(range(4)):
        t=[q[i] for q,i in zip(Q,b)]
        assert prod(t[:3])**2>N and (prod(S)*prod(t[:2]))**2>N
        n=prod(S+t)
        p=N-n
        f=factor(p)
        assert (len(f)==1)==(parity(b)==0)
        assert N<4*p and 3*p<=N
        rows.append(dict(perm=b,color=parity(b),q=t,n=n,p=p,factors=f))
        for k in range(len(S+t)):
            for u in combinations(S+t,k):
                d=prod(u)
                if d*d<=N:
                    c[d,min(x for x in S+t if x not in u)]+=(-1)**parity(b)
    assert all(x==0 for x in c.values()) and len({r['n'] for r in rows})==24
    return dict(N=N,S=S,Q=Q,active_d=len({d for d,q in c}),active_cells=len(c),sqrt_floor=isqrt(N),rows=rows)
if __name__=='__main__':
    print(json.dumps(verify(N,S,Q),indent=2))
