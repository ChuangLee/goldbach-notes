"""Finite signed prefix tests. Exact lower and upper bounds use only rationals."""
from fractions import Fraction as Q
from math import comb, factorial, isqrt
from itertools import combinations


def partial(smaller,depth):
    return (1 if not smaller else
            (-1)**depth*comb(smaller-1,depth) if smaller>depth else 0)


def direct(smaller,depth):
    return sum((-1)**r for r in range(depth+1) for _ in combinations(range(smaller),r))


def certificate(K, bits=None):
    # Marks in (1/(2h),1/h]. All additional marks are smaller than the first.
    assert K>=3
    h=2*K
    # One PD piece > 1-1/(v-1), and Poisson(2) == 1.
    target=Q(1,8*h)
    def bound(b):
        u=2**b
        # s >= u/(2h), v>=u/2, rho(s-1) <= 1/(s-1).
        # E[2^-K(v-1)] <= 1/sqrt(v-1), Poi(2) mass at i <= 8*2^-i.
        error=sum(Q(b**r,factorial(r))*(Q(4*h, u//(2*h)-1)+
                  Q(16*2**r,isqrt(u//2-1))) for r in range(K-1))
        return error
    if bits is None:
        bits=12
        while bound(bits)>=target/8:
            bits+=2
    gap=target-bound(bits)
    assert gap>0
    return dict(K=K, first_band=[f'1/{2*h}',f'1/{h}'], max_arity=K-1,
                log2_cutoff=bits, min_signal=str(target), max_error=str(bound(bits)),
                guaranteed_gap=str(gap), gap_approx=float(gap),
                sign=(-1)**(K-2))


def exposure(t,K,bits):
    """Signed high-layer leakage before subtracting the constant reference table."""
    if not t or min(t)<=2.**(-bits):
        return 0
    h=2*K
    return sum(partial(sum(y<x for y in t),K-2)-int(x==min(t))
               for x in t if 1/(2*h)<x<=1/h)


def weights(K,c):
    c=Q(c)
    assert c>1 and K>=3
    M=K-2
    return [Q(comb(M,m))*(c*c-1)**m/c**(2*M) for m in range(M+1)]


def response(j,w):
    return sum(z*partial(j,i) for i,z in enumerate(w))


def mixed(t,K,c):
    w=weights(K,c)
    h=2*K
    if not t or min(t)<=Q(1,2**(24*K)):return Q(0)
    return sum((response(sum(y<x for y in t),w)-int(x==min(t))
                for x in t if Q(1,2*h)<x<=Q(1,h)),Q(0))


def mixing(K,c):
    w=weights(K,c)
    return dict(K=K,c=str(c),log2_cutoff=24*K,weights=list(map(str,w)),
                q_0_to_12=[str(response(j,w)) for j in range(13)],
                lower=str((c-1)**2*c**(K-2)/(32*K)))


def power(beta,xi):
    """Rational check for the asymptotic decay in (6), before exponentiation."""
    assert beta>0 and 0<xi<1
    margin=(1-xi)**2-8*beta*(1+xi)
    assert margin>0
    return dict(beta=str(beta),xi=str(xi),margin=str(margin),
                exponent=xi.numerator/xi.denominator-1+2*(2*float(beta*(1+xi)))**.5)


def output():
    ks=(3,4,5,6,8,12,16,24,32)
    return dict(prefix=[certificate(k,50 if k==4 else None) for k in ks],
                mixture=[mixing(k,Q(3,2)) for k in ks],
                power=[power(Q(1,8)-Q(1,10**i),Q(1,10**i)) for i in range(2,7)])


if __name__=='__main__':
    import json
    print(json.dumps(output(),indent=2))
