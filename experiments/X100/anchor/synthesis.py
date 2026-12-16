"""Offline deterministic construction of a small numerical test set.

Search public parameter windows in increasing order. Only N is handed to the
extractor. The trial factorization below is part of generating and classifying
synthetic inputs, never an oracle called by the solution routine.
"""
from math import isqrt, gcd
import json


def primes(limit):
    sieve = bytearray([1]) * (limit + 1)
    sieve[:2] = b"\0\0"
    for p in range(2, 1 + isqrt(limit)):
        if sieve[p]:
            sieve[p*p::p] = b"\0" * ((limit-p*p)//p+1)
    return [p for p, ok in enumerate(sieve) if ok]


def maxfactor(n, base):
    largest=1
    for p in base:
        if p*p>n:
            break
        if n%p==0:
            largest=p
            while n%p==0:
                n//=p
    return max(largest,n)


def factor_pair(n, base, floor):
    for p in base:
        if p*p>=n:
            return
        if n%p==0:
            if p<=floor:
                return
            q=n//p
            for r in base:
                if r*r>q:
                    return p,q
                if q%r==0:
                    return
            return


def batch(start, B, A, count, hard=True):
    base=primes(2*start)
    samples=[]
    searched=0
    for ell in base:
        if ell<start:
            continue
        searched+=1
        N=2*ell*(ell-5)-1
        pq=factor_pair(N,base,max(B*100,2*A*A))
        if not pq:
            continue
        p,q=pq
        if q>6*p:
            continue
        P=maxfactor(p-1,base)
        Q=maxfactor(q-1,base)
        if hard and min(P,Q)<=B:
            continue
        samples.append({"N":N,"p":p,"q":q,"ell":ell,"offset":ell-start,
                        "p_minus_one_max":P,"q_minus_one_max":Q})
        if len(samples)==count:
            break
    if len(samples)!=count:
        raise ValueError("not enough samples")
    return {"start":start,"A":A,"B":B,"hard":hard,
            "tested_prime_parameters":searched,"samples":samples}


def free_pairs(B=4096,count=4):
    # Independent prime lists, no common-root parametrization of N.
    base=primes(700000)
    primes_set=set(base)
    lb=[p for p in base if 245000<=p<300000 and maxfactor(p-1,base)>B]
    ub=[p for p in base if 390000<=p<450000 and maxfactor(p-1,base)>B]
    result=[]
    for index,(p,q) in enumerate(zip(lb,ub),1):
        n=p*q
        if n%4!=1:
            continue
        ell=(n+9)//2
        if any(ell%r==0 for r in base if r*r<=ell):
            continue
        result.append(dict(N=n,p=p,q=q,index=index,ell=ell,
                           p_minus_one_max=maxfactor(p-1,base),
                           q_minus_one_max=maxfactor(q-1,base)))
        if len(result)>=count:
            return result
    raise ValueError("insufficient samples")


def holdout(count=8):
    base=primes(112000)
    lo=[p for p in base if p>65000]
    hi=[p for p in base if p>110000]
    rows=[]
    for index,(p,q) in enumerate(zip(lo,hi),1):
        if index>count:
            break
        n=p*q
        t=(n+9)//2
        if t%2==0:
            t+=n
        rows.append(dict(index=index,N=n,p=p,q=q,ell=t,
                         ell_prime=all(t%r for r in base if r*r<=t),
                         p_minus_one_max=maxfactor(p-1,base),
                         q_minus_one_max=maxfactor(q-1,base)))
    return rows


def make():
    return {"two_fields":batch(1000000,4096,560,6),"one_field":free_pairs(),"holdout":holdout()}


if __name__=="__main__":
    print(json.dumps(make(),indent=2))
