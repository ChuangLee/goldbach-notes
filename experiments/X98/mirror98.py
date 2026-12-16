#!/usr/bin/env python3
"""Charge the unseen part of a parity probe, and collide it on physical rows."""
from fractions import Fraction as F
from math import prod, factorial, isqrt
from itertools import combinations
from bisect import bisect_left, bisect_right
import json
from check98 import single, assignments
from moments93 import EXAMPLES, unpack, evalat
from bicycle93 import TABLES

def paircost(ex, eta):
    D,K,R,c = unpack(ex)
    p={}
    for (n,m),v in c.items():
        coords=assignments(m,n)
        p[n]=p.get(n,0)+v*factorial(n-1)*len(coords)*single(F(1),coords[0],D,eta)
    total=sum(p.values())
    peak=evalat([F(1)],D,2,K,R,c)
    err=eta*sum(n*(2*n-1)*abs(v)*n**len(m) for (n,m),v in c.items())
    assert total>0 and abs(total-peak)<=err
    return {n:v/total for n,v in p.items()}

def interval(v):
    return [v*10**12//1,-(-v*10**12//1)]

def charges():
    tests={f'moments-{K}':(t,F(1,10**15)) for t in EXAMPLES for K in [t[1]]}
    tests.update({label:((F(1,3),3+len(v),6,v),F(1,10**13)) for label,v in TABLES.items()})
    data={}
    def one(name):
        p=paircost(*tests[name])
        assert sum(p.values())==1
        h=sum(n*v for n,v in p.items())
        data[name]=dict(relative_mass_e12={n:interval(v) for n,v in p.items()},
                        W_e12=interval(h),WW_e12=interval(h*h))
        return h
    x,y,h,g=map(one,tests)
    data['bicycle']=dict(PW_e12=interval(h),WW_e12=interval(2*h*g-g*g))
    assert x*y*h*g*(2*h-g)
    return data

def classify(N):
    # Odd, squarefree primes and all 3-factor rows with min length > 7/26.
    L=(N+2)//3
    U=N-L
    prime=bytearray(b'\1')*(U+1)
    prime[:2]=b'\0\0'
    for p in range(2,isqrt(U)+1):
        if prime[p]:
            prime[p*p::p]=b'\0'*((U-p*p)//p+1)
    small=[p for p in range(3,isqrt(U)+1,2) if prime[p]]
    triples={}
    for i,p in enumerate(small):
        if p**3>U:break
        if p**26<=L**7:continue
        for j in range(i+1,len(small)):
            q=small[j]
            if p*q*q>=U:break
            m=p*q
            a=max(j+1,bisect_left(small,(L+m-1)//m))
            b=bisect_right(small,U//m)
            for r in small[a:b]:
                n=m*r
                if p**26>n**7:
                    assert L<=n<=U and n not in triples
                    triples[n]=(p,q,r)
    rows={k:[] for k in ('11','13','31','33')}
    for x in range(L,U+1):
        y=N-x
        if not (prime[x] or x in triples) or not (prime[y] or y in triples):continue
        a,b=triples.get(x,(x,)),triples.get(y,(y,))
        rows[str(len(a))+str(len(b))].append((a,b))
    assert all(rows.values()), (N,{k:len(v) for k,v in rows.items()})
    tests={k:min(v,key=lambda t:(abs(2*prod(t[0])-N), t)) for k,v in rows.items()}
    for a,b in tests.values():
        assert prod(a)+prod(b)==N
        for t in a,b:
            assert all(prime[p] for p in t) and len(set(t))==len(t)
            if len(t)==3:assert min(t)**26>prod(t)**7 and max(t)**2<prod(t)
    def mirror(t,wide):
        # 1 to 1/2, 0 after 7/13; respectively 1 at 0, 0 after 7/26.
        z=0
        for k in range(len(t)+1):
            for s in combinations(t,k):
                d=prod(s)
                if (wide and d**2<=prod(t)) or d==1:z+=(-1)**k
                else:assert d**(13 if wide else 26)>prod(t)**7
        return (-1)**(len(t)+1)*z*z
    def read(kk,wide):
        vals=[]
        for k in kk:
            a,b=tests[k]
            p,q=int(len(a)==1),int(len(b)==1)
            z,u=mirror(a,wide),mirror(b,wide)
            vals.append([p*q,p,q,z,u,p*u,z*q,z*u])
        return [sum(v) for v in zip(*vals)]
    def evaluate(wide):
        return [read(('11','33'),wide),read(('13','31'),wide)]
    short=evaluate(False)
    wide=evaluate(True)
    assert short[0][1:]==short[1][1:] and short[0][0]-short[1][0]==1
    assert wide[0][-1]-wide[1][-1]==9
    return dict(N=N,ordered_counts={k:len(v) for k,v in rows.items()},witness=tests,
                columns=['PP','P1','1P','W1','1W','PW','WP','WW'],narrow=short,wide=wide)

if __name__=='__main__':
    assert __debug__
    print(json.dumps(dict(integrals=charges(),physical=[classify(N) for N in (1648552,2400026)]),indent=2))
