"""Certified lower bounds on full-period V from single and double CRT coordinates.
Memory estimate: integer vectors have at most 97*89 elements (< 2 MiB plus interpreter).
"""
from fractions import Fraction
from itertools import combinations
from math import gcd, prod, isqrt

PS = (2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97)


def divisors(ps):
    ds = [(1,1)]
    for p in ps:
        ds += [(d*p,-m) for d,m in ds]
    return ds


def projected_energy(ps, kept):
    d=prod(kept)
    N=[x+(x%2)*d for x in range(d)]
    small=2*d
    scaled=[0]*d
    # Evaluate (1) in integer arithmetic for the sieve on {2} union kept.
    ds=divisors((2,)+kept)
    for u,mu in ds:
        if u<=2:
            continue
        for s,ms in ds:
            if gcd(u,s)!=1:
                continue
            inv=pow(s,-1,u)
            b=[0]+[(small//u)*(2*y-u) for y in range(1,u)]
            for i,n in enumerate(N):
                if gcd(s,n)==1:
                    scaled[i]-=mu*ms*b[(n*inv)%u]
    scale=Fraction(1,small)
    for p in ps[1:]:
        if p in kept:
            continue
        inv=pow(p,-1,d)
        scaled=[scaled[i]-scaled[i*inv%d] for i in range(d)]
        scale*=Fraction(p-1,p)
    return scale*scale*Fraction(sum(x*x for x in scaled),d)


def lower_bounds(ps):
    single={p:projected_energy(ps,(p,)) for p in ps[1:]}
    first=sum(single.values())
    second=first
    for p,q in combinations(ps[1:],2):
        extra=projected_energy(ps,(p,q))-single[p]-single[q]
        assert extra>=0
        second+=extra
    return first,second


def exact_counterexample():
    ps=PS[:4]; P=prod(ps)
    scaled=[]
    for n in range(2,P+1,2):
        pairs=sum(gcd(a,P)==1 and gcd(n-a,P)==1 for a in range(1,n))
        scaled.append(P*pairs-n*prod(p-2+int(n%p==0) for p in ps))
    other=[scaled[(5*(i+1)-1)%len(scaled)] for i in range(len(scaled))]
    def moment(x,y):
        return Fraction(sum(a*b for a,b in zip(x,y)),len(x)*P*P)
    print('w=7 k=5: V C W =',moment(scaled,scaled),moment(scaled,other),moment(other,other))


if __name__=='__main__':
    print('P =',prod(PS))
    for order,bound in enumerate(lower_bounds(PS),1):
        print('projection order',order,'floor(V lower bound) =',int(bound),'RMS >',isqrt(int(bound)))
    exact_counterexample()
