"""Uniform-in-group coefficient correction. Construct using first-end primality only."""
from math import isqrt,lcm,gcd
from local import sieve, mobius
import json

def build(X,centers,P,R):
    U=isqrt(X)
    assert (R+1)**3>X
    mu=mobius(U,P)
    D=1
    old=1
    for p in range(3,U+1,2):
        if P[p]:
            power=p
            while 3*power*p<=X:
                power*=p
            D*=power if p<=R else p
            old*=power
    weights=[D*b for b in mu]
    wrong=weights.copy()
    fixes=[]
    scanned=0
    for p in range((R+1)|1,isqrt(X//3)+1,2):
        if not P[p]:
            continue
        M=p
        v=[]
        for t in range((X//(2*p)+1)|1, X//p+1,2):
            x=p*t
            scanned+=1
            if not any(X<2*(n-x)<=2*X and P[n-x] for n in centers):
                continue
            if not t%p:
                t//=p
                v.append(t)
            M=lcm(M,p*t)
        if v:
            assert M%(p*p) and not D%p
            c=(-D//p*pow(M//p,-1,p))%p
            if 2*c>p:
                c-=p
            assert not (D+c*M)%(p*p)
            for d in range(p,U+1,2*p):
                weights[d]+=mu[d]*c*M
            wrong[p]+=mu[p]*c*M
            fixes.append([p,v,M.bit_length()])
    return weights,wrong,dict(cut=R,potential_rows=scanned,repairs=fixes,D_bits=D.bit_length(),
      fixed_bits=max(abs(weights[d]) for d in range(1,U+1,2)).bit_length(),old_bits=old.bit_length())


def trial(X,centers):
    P=sieve(X)
    U=isqrt(X)
    R=U//4
    while (R+1)**3<=X:
        R+=1
    weights,wrong,report=build(X,centers,P,R)
    # Audit only now. Sum coefficients by updating composite multiples; no factorization used.
    C=[0]*(X+1)
    wrong_C=C.copy()
    for d in range(1,U+1,2):
        for x in range(((X//(2*d)+1)|1)*d,X+1,2*d):
            C[x]+=weights[d]
            wrong_C[x]+=wrong[d]
    fail=None
    comp=prime=0
    for x in range((X//2+1)|1,X+1,2):
        if not any(X<2*(n-x)<=2*X and P[n-x] for n in centers):
            continue
        if P[x]:
            assert C[x]%x
            prime+=1
        else:
            assert not C[x]%x
            if fail is None and wrong_C[x]%x:
                fail=[x,wrong_C[x]%x]
            comp+=1
    return dict(X=X,N=centers,composite=comp,prime=prime,only_prime_coefficient_error=fail,**report)


if __name__=='__main__':
    tests=[(1600,[2400]),(10000,[15000]),(10000,[15002]),(65536,[98304]),(100000,[158122]),
           (250000,[390000]),(250000,[375000,388242,390000,403404]),
           (1000000,[1501500]),(1000000,[1501500,1540128,1612320]),(110751,[169980])]
    print(json.dumps([trial(X,N) for X,N in tests],indent=2))
