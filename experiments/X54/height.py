"""Finite lower bounds for coefficient height, using only actual composite rows."""
from collections import defaultdict
from math import gcd, isqrt, lcm, log
import json


def factor_table(n):
    F = list(range(n+1))
    for a in range(2,isqrt(n)+1):
        if F[a]==a:
            for b in range(a*a,n+1,a):
                if F[b]==b:
                    F[b]=a
    return F


def divisors(n, F):
    div = [1]
    while n>1:
        p=F[n]
        q=1
        ext=[]
        while n%p==0:
            n//=p
            q*=p
            ext.extend(q*d for d in div)
        div.extend(ext)
    return sorted(div)


def setup(X, N):
    U=isqrt(X)
    F=factor_table(X)
    mu={1:1}
    subs={}
    D=1
    for d in range(3,U+1,2):
        a=F[d]
        mu[d]=0 if d%(a*a)==0 else -mu[d//a]
        subs[d]=divisors(d,F)
        if a==d:
            q=d
            while 3*q*d<=X:
                q*=d
            D*=q
    rows=[]
    P=[1]*(U+1)
    cap=2*U+U.bit_length()
    # Generate composite x only, then check the actual source prime.
    for x in range((X//2+1)|1,X+1,2):
        p=N-x
        if not (X<2*p<=2*X and F[p]==p and F[x]!=x):
            continue
        factors=divisors(x,F)
        u=max(d for d in factors if d>1 and F[d]==d)
        if u>U and P[x//u].bit_length()<=cap:
            P[x//u]*=u
        rows.append((x,[d for d in factors if d<=U]))
    Dmu=1
    for x,ds in rows:
        Dmu=lcm(Dmu,x//gcd(x,sum(mu[d] for d in ds)))
    assert D%Dmu==0
    return U,mu,subs,rows,P,D,Dmu


def force(table,bits):
    U,mu,subs,rows,P,D,Dmu=table
    H=1<<bits
    forced={1}
    for d,ds in subs.items():
        if P[d]>len(ds)*H and all(e in forced for e in ds[:-1]):
            forced.add(d)
    static=1
    mixed=1
    seen=defaultdict(dict)
    for x,ds in rows:
        holes=[d for d in ds if d not in forced]
        if len(holes)>1:
            continue
        coeff=sum(mu[d] for d in ds if d in forced)
        if not holes:
            static=lcm(static,x//gcd(x,coeff))
            continue
        d=holes[0]
        if coeff not in seen[d]:
            for prev,y in seen[d].items():
                h=gcd(x,y)
                mixed=lcm(mixed,h//gcd(h,coeff-prev))
            seen[d][coeff]=x
    must=lcm(static,mixed)
    assert Dmu%must==0 or Dmu>H
    return dict(bits=bits, forced=len(forced), static_bits=static.bit_length(),
                mixed_bits=mixed.bit_length(), necessary_bits=must.bit_length(),
                rejects=must>H)


def solve(X,N):
    table=setup(X,N)
    U,mu,subs,rows,P,D,Dmu=table
    # Binary refinement retains a certified bound even if the tested rule is nonmonotone.
    lo=0
    hi=Dmu.bit_length()
    while hi-lo>1:
        mid=(lo+hi)//2
        if force(table,mid)['rejects']:
            lo=mid
        else:
            hi=mid
    result=force(table,lo)
    return dict(X=X,N=N,U=U,rows=len(rows),lower=result,
                mu_bits=Dmu.bit_length(),universal_bits=D.bit_length(),
                lower_over_sqrt=round(lo*log(2)/X**.5,6) if result['rejects'] else 0,
                mu_over_sqrt=round(log(Dmu)/X**.5,6))


if __name__=='__main__':
    print(json.dumps([solve(X,N) for X,N in ((1600,2400),(10000,15000),
        (65536,98304),(100000,158122),(250000,390000),(400000,641012),
        (600000,974482),(1000000,1501500))],indent=2))
