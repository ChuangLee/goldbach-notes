"""Exact degree/rank certificates and root isolation examples. Standard library only."""
from fractions import Fraction as F
import json


def rank_mod(rows, prime=1000000007):
    pivots = {}
    for row in rows:
        v = list(row)
        for i in range(len(v)):
            x = v[i]%prime
            if not x:
                continue
            if i not in pivots:
                inv = pow(x,-1,prime)
                pivots[i] = [a*inv%prime for a in v]
                break
            v = [(a-x*b)%prime for a,b in zip(v,pivots[i])]
    return len(pivots)


def price(n, d, trace):
    assert n>0 and d>=0
    if not d or not trace and d%2==0:
        return n
    return max(n,2*n-2*(d-d//4))


def example(d):
    """Choose the 2L pure sample points by isolating their simple real roots.

    q(x)=2 prod_{j=1}^L (x-(2j-1)-i/D).  f(x)=1+x/(2L).
    A(x)=1 or 1-f(x)S(x)/H^2, S=1+x^2+...+x^(2k).
    det of the compressed two-dimensional form has sign of A*f-|q|^2.
    """
    k = d//4
    ell = d-k
    n = 2*ell
    D = 16*(n+1)**ell
    H = 4*sum(n**(2*i) for i in range(k+1))
    assert 2*k+1<=d
    # Real and imaginary coefficients of D^L q. No root finding.
    u, v = [2], [0]
    for j in range(1,n,2):
        x = [0]+u
        y = [0]+v
        u = u+[0]
        v = v+[0]
        u,v = ([D*(a-j*b)+c for a,b,c in zip(x,u,v)],
               [D*(a-j*b)-c for a,b,c in zip(y,v,u)])
    assert len(u)==ell+1 and u[-1]==2*D**ell and v[-2]==-2*ell*D**(ell-1)
    # All coefficients used by both kinds of blocks. The factor S or fS
    # changes the first entry by a linear combination of the listed entries.
    def shift(p,j):
        return [0]*j+p+[0]*(d+1-j-len(p))
    polynomials = [shift([1],0)]+[shift([n,1],j) for j in range(2*k+1)]
    polynomials += [shift(p,j) for j in range(k+1) for p in (u,v)]
    rank = rank_mod(polynomials)
    assert rank==d+1,(rank,d)
    if d<=32 or d in (63,64):
        # All signs are integer comparisons. The degree of the determinant
        # is at most n. n sign changes force one simple zero in each interval.
        for x in range(n+1):
            def value(poly):
                z = 0
                for c in reversed(poly):
                    z = z*x+c
                return z
            Q = value(u)**2+value(v)**2
            assert Q == 4*product((D*(x-j))**2+1 for j in range(1,n,2))
            S = sum(x**(2*i) for i in range(k+1))
            for tr in (0,1):
                a = n*H*H-tr*(n+x)*S
                assert a>0
                det = a*(n+x)*D**n-Q*n*n*H*H
                assert det>0 if x%2 else det<0
    return rank


def product(factors):
    result = 1
    for v in factors:
        result *= v
    return result


def run():
    ranks = list(map(example,range(1,65)))
    # d=2. traceless part uses q=(x^2-3+i*x)/sqrt(5). Gram rank changes
    # exactly at +/-1,+/-2; the sample comprises four contacts and open points.
    X = [F(j,6) for j in range(-12,13) if abs(j)>=6]
    ranks2 = [1 if (x*x-3)**2+x*x==5 else 2 for x in X]
    assert all((x*x-3)**2+x*x<=5 for x in X)
    assert sum(ranks2)==price(len(X),2,True)
    assert price(len(X),2,False)==len(X)
    return dict(degrees=[1,64],coeff_rank=ranks,root_checks=[*range(1,33),63,64],
                n14=dict(x=[str(x) for x in X],trace=ranks2),
                n100=[[d,price(100,d,False)-100,price(100,d,True)-100] for d in range(13)])


if __name__=='__main__':
    print(json.dumps(run(),sort_keys=True))
