"""CARRY local-information baseline. No complementary primality test until audit."""
from math import isqrt
from functools import lru_cache
import json

def sieve(X):
    P=bytearray([1])*(X+1)
    P[:2]=bytes(2)
    for a in range(2,isqrt(X)+1):
        if P[a]:
            P[a*a::a]=bytes((X-a*a)//a+1)
    return P

def mobius(U,P):
    mu=[1]*(U+1)
    for p in range(2,U+1):
        if not P[p]:
            continue
        for d in range(p,U+1,p):
            mu[d]*=-1
        for d in range(p*p,U+1,p*p):
            mu[d]=0
    return mu

def measures(X,N,rows,small):
    U=isqrt(X)
    M=1<<(8*X*X).bit_length()
    b=X.bit_length()
    K=M*4096*b**5
    s=K.bit_length()
    # The log approximation is a lower bound, error < (s+1)*b/K.
    err=(s+1)*b
    assert 8*M*(b+1)*err<K
    def partial_log(a,c):
        y=0
        n,d=a,c
        for i in range(1,2*s,2):
            y+=2*K*n//(d*i)
            n*=a*a
            d*=c*c
        return y

    log2=partial_log(1,3)
    @lru_cache(None)
    def fixed_log(x):
        j=x.bit_length()-1
        y=1<<j
        return j*log2 + partial_log(x-y,x+y)

    mu=mobius(U,small)
    sums={p:0 for p in rows}
    C=0
    checks=0
    for d in range(1,U+1,2):
        if mu[d]:
            for p in rows:
                checks+=1
                if p%d==N%d:
                    sums[p]+=mu[d]
                    C+=mu[d]
    J=0
    touched=0
    for ell in range(3,U+1,2):
        if not small[ell]:
            continue
        for p in rows:
            x=N-p
            assert X<2*x<=2*X and x%2
            if x%ell or not sums[p]:
                continue
            t=x
            v=0
            while not t%ell:
                v+=1
                t//=ell
            u=fixed_log(x)
            assert u>=K
            val=(M*v*fixed_log(ell)+u//2)//u
            J+=sums[p]*val
            touched+=1
    return dict(C=C,touched=touched,AP_tests=checks,scale=M,register=J,
                bits=abs(J).bit_length()+1,G=C-(J+M//2)//M)


def run(X,N):
    P=sieve(X)
    rows=[p for p in range(X//2+1,X+1) if P[p] and X<2*(N-p)<=2*X]
    U=isqrt(X)
    final=measures(X,N,rows,P[:U+1])
    true=sum(P[N-p] for p in rows)
    keep=[p for p in rows if not P[N-p]]
    anti=measures(X,N,keep,P[:U+1])
    assert true==final["G"] and anti["G"]==0
    assert final["register"]==anti["register"]
    return dict(X=X,N=N,rows=len(rows),seen=final,anti=anti,true=true)

if __name__=='__main__':
    print(json.dumps([run(X,N) for X,N in [(1600,2400),(10000,15000),(65536,98304),
        (100000,158122),(250000,390000),(110751,169980)]],indent=2))
