"""Check local AP factors with exact rationals and count real first-endpoint examples."""
from fractions import Fraction as F
from math import gcd, isqrt
import json


def primes(n):
    p=bytearray([1])*(n+1)
    p[:2]=b'\0\0'
    for a in range(2,isqrt(n)+1):
        if p[a]:
            p[a*a::a]=bytes((n-a*a)//a+1)
    return p


def local(N,d,M):
    assert gcd(d,M)==1
    allowed=sum(gcd(a*(N-d*a),M)==1 for a in range(M))
    product=F(M)
    phi=F(M)
    sigma=F(1)
    isprime=primes(M)
    for ell in range(2,M+1):
        if isprime[ell] and M%ell==0:
            product*=F(ell-1-int(N%ell!=0),ell)
            phi*=F(ell-1,ell)
            sigma*=F(ell,ell-1) if N%ell==0 else 1-F(1,(ell-1)**2)
    assert product==allowed
    ratio=F(M)/(phi**2*sigma)
    assert ratio*allowed==1
    return dict(N=N,d=d,M=M,classes=allowed,relative=str(ratio),
                wrong_without_shared_q=str(1/(phi*sigma)))


def actual(X,N,d,M,shape):
    p=primes(X)
    counts=[0]*M
    ids=[a for a in range(M) if gcd(a*(N-d*a),M)==1]
    # The shape windows in this small check are specified by actual primes.
    def ok(y):
        if shape=='prime':
            return p[y]
        for i in (41,43,47,53):
            if y%i: continue
            for j in (59,61,67,71):
                if y%j: continue
                v=y//(i*j)
                if v>71 and p[v]:
                    return True
        return False
    for y in range(X//(2*d)+1,X//d+1):
        a=N-d*y
        if X<2*a<=2*X and p[a] and ok(y):
            counts[y%M]+=1
    assert all(counts[a]==0 for a in range(M) if a not in ids)
    return dict(X=X,N=N,d=d,M=M,shape=shape,allowed=ids,counts=counts,
                missing_allowed=[a for a in ids if counts[a]==0])


if __name__=='__main__':
    tested=0
    for N in range(30,66,2):
        for M in range(1,101):
            local(N,101,M)
            tested+=1
    cases=[(1000000,1648552,1,32,'prime'),(1000000,1648552,37,15,'prime'),
           (1000000,1648552,1,24,'triple'),(1000000,1648552,41**2,8,'prime'),
           (1200000,1931126,43**2,16,'prime')]
    print(json.dumps(dict(local_checks=tested,local_examples=[local(1648552,101,m)
                         for m in (1,2,4,8,15,24,36,60,81)],
                          examples=[actual(*args) for args in cases]),indent=2))
