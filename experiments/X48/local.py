"""Finite exact checks on (3) and on the two symmetrised rows in (6) of the short proof."""
from fractions import Fraction as Q
from itertools import combinations
from math import prod
import json


def local():
    primes=(2,3,5,7,11,13)
    sets=[t for r in range(7) for t in combinations(primes,r)]
    def c(t,n):return prod(p-1 if n%p==0 else -1 for p in t)
    def phi(t):return prod(p-1 for p in t)
    tests=0
    blocked=0
    for p in primes[1:]:
        weights=[Q(-1 if p in t else 1,phi(t)*phi([x for x in t if x!=p])) for t in sets]
        for n in range(2,1001,2):
            direct=sum(w*c(t,n) for t,w in zip(sets,weights))
            euler=prod(1+Q(c([v],n),(v-1)**2) for v in primes)
            assert direct==euler*(n%p!=0)*Q(p-1,p-2)
            blocked+=int(direct==0)
            tests+=1
    return dict(primes=primes,moduli=len(sets),values=tests,blocked=blocked)


def kernel():
    # K(t) is even and nonnegative. Use arbitrary nonnegative rational
    # cyclic kernels. The two terms from 2ab<=a^2+b^2 must agree exactly.
    period=47
    inner=[5,7,11,13]
    outer=list(range(4,36))
    for i in range(40):
        def weight(j):return ((i+3)*(j+5)+j*j)%19
        K=[weight(min(j,period-j)) for j in range(period)]
        a=[(weight(j)+i*j)%17 for j in range(period)]
        b=[weight(j*j+i)%23 for j in range(period)]
        lhs=u=v=w=0
        for x in range(period):
            for y in range(period):
                left=a[x]*b[y]
                right=a[y]*b[x]
                m=sum(K[(p*x-r*y)%period] for p in inner for r in inner)
                full=sum(K[(p*x-r*y)%period] for p in outer for r in inner)
                lhs+=left*right*m
                u+=left**2*m
                v+=right**2*m
                w+=left**2*full
        assert lhs<=u==v and v<=w
    return dict(cyclic_length=period,checks=40)


if __name__=='__main__':
    print(json.dumps(dict(euler=local(),row=kernel()),indent=2))
