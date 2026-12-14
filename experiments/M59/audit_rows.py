"""Factor the reverse search candidates, then price the full third window."""
import json
from collections import Counter
from math import gcd,prod,isqrt
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path[:0]=[str(ROOT/'x/rev/gen/X24'),str(ROOT/'experiments/M55')]
from windows24 import split,grid
from history import prime
from orient import owner


def factors(u):
    f=sorted(split(u))
    assert prod(f)==u and all(prime(q) for q in f)
    return f


def endpoints(n,x):
    return [factors(x),factors(n-x)]


def hits(n,x,F,R,D):
    # No restriction to a designated responsible factor or sign.
    H=[]
    for a,(u,f) in enumerate(zip((x,n-x),F),1):
        for q in set(f):
            if q==u:continue
            for e,c,v,k in grid(n,u,a,3,3*u-a*n,q,D=D,R=R):
                H.append([e,c,v,a,q,k])
    assert H
    return sorted(h for h in H if h[0]==min(H)[0])


def price(n,xs):
    rows=[endpoints(n,x) for x in xs]
    assert all(min(x,n-x)>isqrt(n) for x in xs)
    clauses=[[(q,i) for i,f in enumerate(F) for q in sorted(set(f)) if q*q<=n] for F in rows]
    G,C=owner(n,clauses,())
    return dict(block=rows,G=G,C=C)


def kind(h):
    e,c,v,a,q,k=h
    return abs(k)//gcd(a*e,3*c)


def pair(rec,D=49,R=5):
    n,u,q,p,E,F=rec
    x=n-u
    assert u%12==1 and x==(u-11)//2 and u%q==(u-6)%p==0
    assert n%6==2 and 3*x-n==-11
    rows=[endpoints(n,y) for y in (x,x+6)]
    assert min(min(f) for r in rows for f in r)>31
    A,B=[hits(n,y,f,R,D) for y,f in zip((x,x+6),rows)]
    for y,m,e in ((x,q,E),(x+6,p,F)):
        P=sorted(grid(n,n-y,2,3,3*(n-y)-2*n,m,D=D,R=R))
        assert P[0][0]==e and all(abs(k)>1 for d,c,v,k in P if d==e)
    if min(abs(h[-1]) for h in A+B)<2 or min(A[0][0],B[0][0])<=31:
        return None
    pr=price(n,list(range(x,x+10,2)))
    assert pr['G']==0
    return dict(N=n,x=x,paid=[q,p],first=[A,B],**pr)


def properties(row):
    A,B=row['first']
    yield 'double'
    if A[0][0]==B[0][0]:
        yield 'equal'
        if {v[1] for v in A}&{v[1] for v in B}:yield 'center'
        if {v[2] for v in A}&{v[2] for v in B}:yield 'physical'
    if any(kind(h)>1 for h in A+B):yield 'some_reduced'
    if all(kind(h)>1 for h in A+B):yield 'both_reduced'
    if all(len(row['block'][i][0])==1 for i in [0,3]):yield 'prime_left'
    yield 'cost'+str(row['C'])


def evaluate(records):
    positive={}
    for rec in sorted(records):
        r=pair(rec)
        if r:
            assert positive.setdefault(r['N'],r)==r
    freq=Counter()
    examples={}
    for n,r in sorted(positive.items()):
        for k in properties(r):
            freq[k]+=1
            examples.setdefault(k,n)
    return dict(counts=dict(freq),first=examples,rows=list(positive.values()))


if __name__=='__main__':
    data=evaluate(list(map(json.loads,sys.stdin)))
    print(data['counts'],data['first'])
    for r in data['rows']:
        if r['N'] in data['first'].values():print(r['N'],r['first'],r['C'])
