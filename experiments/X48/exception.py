"""Small exact counterexamples to dropping repetitions or non-units in Fourier."""
from collections import Counter
from fractions import Fraction as Q
from math import gcd, isqrt
from itertools import product
import json


def factors(n):
    a=[]
    for k in range(2,isqrt(n)+1):
        while n%k==0:
            a.append(k)
            n//=k
    return a+([n] if n>1 else [])


def mu(n):
    t=factors(n)
    return 0 if len(set(t))!=len(t) else (-1)**len(t)


def phi(n):
    for p in set(factors(n)):n=n//p*(p-1)
    return n


def layer(k,limit,T):
    # k h_k = sum_j h_(k-j)*p_j, with multiplicative convolution.
    primes=[p for p in range(T+1,limit+1) if factors(p)==[p]]
    h=[{1:1}]
    for r in range(1,k+1):
        v=Counter()
        for j in range(1,r+1):
            for p in primes:
                b=p**j
                if b>limit:break
                for x,c in h[r-j].items():
                    if b*x<=limit:v[b*x]+=c
        assert all(c==r for c in v.values())
        h.append({n:1 for n in v})
    return h


def verify(T,M,K):
    h=layer(K,M,T)
    natural={n:len(p) for n in range(1,M+1)
             if len(p:=factors(n))<=K and (not p or min(p)>T)}
    assert natural=={n:k for k,r in enumerate(h) for n in r}
    rows=0;nonunit=0;lost=None
    for q in range(2,isqrt(M)+1):
        divs=[i for i in range(1,q+1) if q%i==0]
        for k in range(1,K+1):
            straight=Counter((n%q) for n in h[k])
            split=Counter()
            for d in divs:
                if d not in natural or natural[d]>k:continue
                for m in h[k-natural[d]]:
                    n=d*m
                    if n<=M and gcd(m,q//d)==1:
                        split[n%q]+=1
                        nonunit+=int(d>1)
                        if d>1 and gcd(d,m)>1 and lost is None:
                            lost=dict(q=q,d=d,m=m,n=n,k=k)
            assert straight==split
            # The average over numerators of the rational exponential
            # is mu(q/d)/phi(q/d). Check via the divisor formula for c_q.
            avg=sum((Q(cnt*mu(q//gcd(q,z)),phi(q//gcd(q,z))) for z,cnt in split.items()),Q(0))
            check=sum(cnt*sum(d*mu(q//d) for d in divs if z%d==0) for z,cnt in straight.items())
            assert avg*phi(q)==check
            rows+=1
    assert nonunit and lost
    return dict(T=T,limit=M,counts=[len(x) for x in h],rational_classes=rows,
                nonunit_incidences=nonunit,first_shared_factor=lost)


def cycle():
    # The naive pi^*k/k! gives a wrong answer even at y=25.
    xs=[5,7,11]
    table=Counter(a*b for a,b in product(xs,repeat=2))
    return {x:str(Q(y,2)) for x,y in table.items() if y!=2}


if __name__=='__main__':
    print(json.dumps(dict(naive_half=cycle(),tests=[verify(*z) for z in
           [(2,729,6),(4,4096,5),(11,10000,4)]]),indent=2))
