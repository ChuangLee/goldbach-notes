#!/usr/bin/env python3
"""Toy exact checks for CRT parity and the coefficient supports of PADDING.
The small toy values for A, S and the leading coefficient are intentional.
No empirical claim on the extra analytic hypothesis follows.
"""
from collections import Counter,defaultdict
from itertools import product
from math import gcd, prod
import json


def classes(a,b,Q):
    det=a-b
    S=2*det*Q
    odd=S//(S&-S)
    groups=defaultdict(Counter)
    fine=defaultdict(Counter)
    for x,y in product(range(S),repeat=2):
        if (x-y)%det:
            continue
        w=(x-y)//det
        v=x-a*w
        if (v+2*w)%Q!=1%Q:
            continue
        tag=(v%2)*2+(w%2)
        groups[x%odd,y%odd][tag]+=1
        fine[x%(S//2),y%(S//2)][tag]+=1
    assert all(len(g)==4 and len(set(g.values()))==1 for g in groups.values())
    sample=next(iter(groups.values()))
    fs=next(iter(fine.values()))
    assert (len(fs)==4) == (det%2==1)
    return dict(a=a,b=b,Q=Q,mod=S,odd=odd,groups=len(groups),
                good=[sample[i] for i in range(4)],
                half_modulus=[fs[i] for i in range(4)])


def band(x,B,exclude):
    if x<=0 or gcd(x,exclude)!=1:
        return 0
    for p in range(2,B+1):
        if x%p==0:
            if p*p<=B or x%(p*p)==0:
                return 0
            x//=p
    return int(x==1)


def reverse_terms(m,ps,d=1,fac=1):
    if not ps:
        yield d,fac
        return
    while d<=m:
        yield from reverse_terms(m,ps[1:],d,fac)
        fac=-fac
        d*=ps[0]


def deletion():
    B=11
    K=5*7
    terms=list(reverse_terms(4000,[5,7]))
    errors=0
    for n in range(1,4001):
        a=sum(c*band(n//d,B,1) for d,c in terms if n%d==0)
        assert a==band(n,B,K)
        sqfree=sum(c*band(n//d,B,1) for d,c in terms if n%d==0 and d in (1,5,7,35))
        errors+=a!=sqfree
    return dict(B=B,K=K,n=4000,terms=len(terms),wrong_squarefree_inverse=errors)


def filling():
    d=4
    s=10
    bits=d**3*s
    j=d*d*s
    m=1<<j
    assert bits.bit_length()==s
    assert d**3*s<=bits<(d+1)**3*s
    A=13
    W=prod(range(2,A+1))*prod(m-a for a in range(A+1))
    p=next((1<<95)-i for i in range(1,2000,2) if gcd((1<<95)-i,W)==1)
    q=next((1<<96)-i for i in range(1,2000,2) if gcd((1<<96)-i,W*p)==1)
    N=p*q
    assert m<N
    center=m**d
    top=(center-1)//N
    side=N.bit_length()+24
    assert center-2**side>(m-1)**d
    S=30
    coeff=[11,9,13,21,(1<<50)+3]
    def pre(a):
        return sum(c*a**i for i,c in enumerate(coeff))
    F=pre(m)
    assert F*2**side < center*(center-2**side)
    quotients=set()
    hits=search=active=0
    for r in range(top,top-20000,-1):
        search+=1
        Y=r*N
        if gcd(r,W)!=1:
            continue
        assert center-2**side<Y<center and Y.bit_length()==bits
        u=F*pow(S,-1,Y)%Y
        k=(F-S*u)//Y
        assert F-S*u==k*Y and abs(k*center-F)<=(S+1)*center
        quotients.add(k)
        width=(abs(k)*(1<<side)+S-1)//S
        h=0
        while m**h<=width:
            h+=1
        assert h<d
        known=(F-k*center)//(S*m**h)
        high=u//m**h
        assert abs(high-known)<=1
        digits=[(u//m**i)%m for i in range(d)]
        for a in range(1,A+1):
            C=pre(a)-S*sum(v*a**i for i,v in enumerate(digits))
            anchor=pre(a)-S*sum(v*a**i for i,v in enumerate(digits) if i>=h)
            assert 0<=anchor-C<=S*(h+1)*m*A**h
            assert gcd(C,m-a)==gcd(k,m-a)
            if gcd(C,k)==1:
                active+=1
                g=gcd(C,S*(m-a)*35)
                assert (S*35)%g==0
        hits+=1
        if hits==30:
            break
    assert hits==30
    return dict(d=d,s=s,j=j,input_bits=N.bit_length(),padded_bits=bits,
                inspected=search,valid=hits,quotients=len(quotients),active=active,
                toy_A=A,toy_S=S)


if __name__=="__main__":
    print(json.dumps(dict(parity=[classes(*v) for v in ((5,1,3),(7,2,3),(13,5,5))],
                    powers=deletion(),padding=filling()),sort_keys=True,indent=2))
