"""Exact calculations for directed cuts, the missing orientation and long lags."""
from fractions import Fraction as F
from itertools import product
from math import gcd, prod, isqrt, log
import json


def val(matrix):
    return max(sum(abs(sum(s*v for s,v in zip(row,sign))) for row in matrix)
               for sign in product((-1,1),repeat=len(matrix[0])))


def directed(n,seed):
    def kernel(i,a,j,b):
        if i==j:return 0
        return ((i+seed)*(3*j+13*a+2*b+1)+(a+1)*(b+5*j+1))%11-5
    # Nonidentical laws, full signed rectangular optimum (choose columns, best response on rows).
    states=list(product(range(n),range(2)))
    def prob(i,a):
        return F(i+1 if a else n-i,n+1)
    full=val([[prob(i,a)*prob(j,b)*kernel(i,a,j,b) for j,b in states] for i,a in states])
    expected=F(0)
    bound=F(0)
    for x in product(range(2),repeat=n):
        p=prod(prob(i,a) for i,a in enumerate(x))
        m=[[kernel(i,a,j,b) for j,b in enumerate(x)] for i,a in enumerate(x)]
        expected+=p*val(m)
        for z in (m,list(zip(*m))):
            for row in z:
                bound+=p*F(sum(abs(sum(r*y for r,y in zip(row,s)))
                              for s in product((-1,1),repeat=n)),2**n)
    assert 0<=expected-full<=3*bound
    return dict(n=n,seed=seed,population=str(full),expected=str(expected),
                gain=str(expected-full),sum_rad=str(bound))


def factors(n):
    ans=[]
    for p in range(2,isqrt(n)+1):
        if n%p==0:
            ans.append(p)
            n//=p
            if n%p==0:return None
    if n>1:ans.append(n)
    return tuple(ans)


def edge(j,T,c,b,h,k):
    triple=(b+j*c,b,c)
    a,b,_=triple
    A,B=a*h,b*k
    long=(A,B,(A-B)//j)
    for aa,bb,cc in (triple,long):
        assert aa-bb==j*cc and T*cc<bb<aa<2*T*cc and c<=cc<c*c
        for i in (aa,bb,cc):
            assert factors(i) and min(factors(i))>j
        assert gcd(aa*bb,cc)==gcd(aa,bb)==1
    assert set(factors(a))<set(factors(A)) and set(factors(b))<set(factors(B))
    # Check every possible marker in the useful orientation.
    marks=[]
    for full,old,other in ((A,a,B),(B,b,A)):
        for p in set(factors(full))-set(factors(old)):
            r=(other*pow(full//p,-1,j))%j
            assert p%j==r
            marks.append([p,r])
    return dict(j=j,window=T,small=triple,large=long,new=sorted(marks),reverse_new=[])


def main():
    directed_cases=[directed(n,s) for n,s in [(3,7),(4,1),(4,11),(5,19)]]
    # Same marginal bit at all vertices destroys independent sampling.
    # Kij=x_i*x_j. C=R=n/2 sqrt((n-1)/2), bias=n(n-1)/4.
    n=2048
    bias=F(n*(n-1),4)
    assert bias*bias>81*n*n*F(n-1,2)
    # If j shares a prime with the fixed product the marked congruence is not unique.
    bad=[x for x in range(6) if gcd(x,6)==1 and (3*x-3)%6==0]
    assert bad==[1,5]
    orient=[edge(*z) for z in [(2,4,109,437,97,109),(4,6,331,1987,307,331),
                                      (6,8,253,2041,241,253),(6,8,409,3277,397,409)]]
    s=lambda t: (3*log(2)-2)*t-3*log(2)
    assert s(26)<0<s(27) and s(51)<2<s(52)
    out=dict(directed=directed_cases,shared_bit=dict(n=n,bias=str(bias),beats_even_nine=True),
             lag_not_unit=dict(j=6,solutions=bad),both_orientations=orient,
             threshold=3*log(2)/(3*log(2)-2),logH_gains={t:round(s(t),10) for t in (26,27,51,52)})
    print(json.dumps(out,indent=2,sort_keys=True))


if __name__=='__main__':
    main()
