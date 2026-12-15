"""Integer certificate for the anchored Poisson-Charlier polynomial.
Use: python3 -B experiments/X51/reviews/airy-check.py
Or:  python3 -B experiments/X51/reviews/airy-check.py 19/2 27 --coeff --finite 91
Exact rational input and all bounds. No third-party modules. No file writes.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from math import comb, factorial
import json
import sys


def choose(a,b,k):
    """Nearest permitted m to ceil(lambda), using all even degrees <= k."""
    return min((a+b-1)//b,k//2)


def scaled_charlier(a,b,m,t):
    # a**m C_m(t;a/b).  Degree recurrence.
    v,w = 0,1
    for j in range(m):
        v,w = w,(a+b*(j-t))*w-a*b*j*v
    return w


def values(a,b,m,l,J):
    # Numerators at integer sites.  A second recurrence in the site variable.
    den = scaled_charlier(a,b,m,-l-1)**2
    yield den
    for _ in range(min(l,J)):
        yield 0
    v,w = 0,a**m
    for t in range(J-l):
        yield comb(t+l,l)*w*w
        u = (a+b*(t-m))*w-b*t*v
        assert u%a==0
        v,w = w,u//a


def coefficients(a,b,m,l):
    # Integer coefficients in the binomial basis, common denominator row[0].
    row = list(values(a,b,m,l,2*m+l+3))
    c = []
    while len(row)>3:
        c.append(row[0])
        row = [y-x for x,y in zip(row,row[1:])]
    assert not any(row)
    for j in (0,l+1,2*m+l+5):
        num = c[0] if not j else comb(j-1,l)*scaled_charlier(a,b,m,j-l-1)**2
        assert sum(comb(j,i)*v for i,v in enumerate(c))==num
    return c


def integral_pade(a,b,m,l):
    # Common denominator (m+l)! b**(m+l) for the two P polynomials.
    def P(r,sign):
        n = m+l
        term = factorial(n)*b**n
        acc = term
        for i in range(r):
            v = term*(r-i)*a*sign
            u = (i+1)*(n-i)*b
            assert v%u==0
            term = v//u
            acc += term
        return acc
    A,B = P(l,-1),P(m,1)
    assert A>0 and B>0 and l%2==0
    return A,B


def certificate(a,b,m,l,digits=18):
    """Return decimal-unit enclosure for the infinite tail with integer checks."""
    A,B = integral_pade(a,b,m,l)
    precision = 10**digits
    n,p,v,d = 0,1,1,1
    while True:
        if (n+2)*b>a and n>=m:
            # exp(lambda) in [v/d, (v + u/h)/d], no floating operations.
            h = (n+1)*((n+2)*b-a)
            u = p*a*(n+2)
            left = A*v-B*d
            if left>0 and A*u*precision<=h*left:
                break
        n += 1
        p *= a
        v,d = n*b*v+p,n*b*d
    # Normalize for compact intervals even when the answer is very small.
    scale = digits
    while left*10**scale < B*d*10**(digits-1):
        scale += 1
    lo = left*10**scale//(B*d)
    hi = -(-((left*h+A*u)*10**scale)//(B*d*h))
    return dict(degree=2*m+l,m=m,zeros=l,taylor=n,interval=[lo,hi],factor10=-scale)


def finite(a,b,m,l,J):
    # Exact numerator with denominator b**J J! * (a**m C_m(-l-1))**2.
    seq = values(a,b,m,l,J)
    den = next(seq)
    acc,p = 0,1
    for j,u in enumerate(seq,1):
        p *= a
        acc = b*j*acc+p*u
        den *= b*j
    return F(acc,den)


def verify(a,b,m,l,cert):
    # Independent identity via exact Newton coefficients and Poisson moments.
    c = coefficients(a,b,m,l)
    v = sum(F(u*a**i,b**i*factorial(i)) for i,u in enumerate(c))/c[0]
    assert v==F(*integral_pade(a,b,m,l))
    # A cancellation-free second enclosure from the positive beta series.
    D = 0
    for i in range(m+1):
        D += comb(m,i)*factorial(l+i)*F(b,a)**(l+i+1)
    y = F(factorial(l)*factorial(m),factorial(l+m+1))
    s = F(0)
    for t in range(cert["taylor"]+1):
        s += y
        y *= F(a*(l+t+1),b*(t+1)*(l+m+t+2))
    ratio = F(a,b*(cert["taylor"]+2))
    assert ratio<1
    tlo,thi = s/D,(s+y/(1-ratio))/D
    lo,hi = (F(n)*F(10)**cert["factor10"] for n in cert["interval"])
    assert max(lo,tlo)<=min(hi,thi)


def case(lam,k,m=None,digits=18,J=None,coeff=False,test=False):
    lam = F(lam)
    if lam<=0 or k<0 or digits<1 or (J is not None and J<0):
        raise ValueError("positive lambda, digits and nonnegative k and J required")
    a,b = lam.numerator,lam.denominator
    if m is None:
        m = choose(a,b,k)
    if m<0 or 2*m>k:
        raise ValueError("require 0<=2m<=k")
    l = 2*(k//2-m)
    cert = certificate(a,b,m,l,digits)
    cert.update(lam=str(lam),budget=k)
    if coeff:
        c = coefficients(a,b,m,l)
        cert["coeff_binomial_numerators"] = c
        cert["denominator"] = c[0]
    if J is not None:
        z = finite(a,b,m,l,J)
        assert z <= F(cert["interval"][1])*F(10)**cert["factor10"]
        cert.update(J=J,finite=[z.numerator,z.denominator])
    if test:
        verify(a,b,m,l,cert)
    return cert


def run():
    rows = [case("19/2",27,coeff=True,J=91,test=True),
            case("3/2",2,m=0,J=3,test=True)]
    for a in (8,64,216,512,1728,4096):
        w = next(i for i in range(1,17) if i**3==a)
        for s in (0,1,2,4,8):
            rows.append(case(a,2*a+s*w,test=(a<=64)))
    return dict(note="infinite tail in interval times 10^factor10, finite is an exact fraction",rows=rows)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    parser = ArgumentParser()
    parser.add_argument("lam",nargs="?")
    parser.add_argument("k",type=int,nargs="?")
    parser.add_argument("--m",type=int,default=None)
    parser.add_argument("--digits",type=int,default=18)
    parser.add_argument("--finite",type=int)
    parser.add_argument("--coeff",action="store_true")
    args = parser.parse_args()
    if args.lam is None:
        out = run()
    elif args.k is None:
        parser.error("k is required with lambda")
    else:
        out = case(args.lam,args.k,args.m,args.digits,args.finite,args.coeff)
    # Finite rational tails can exceed Python's default decimal conversion limit.
    # Apply this only at output, after parsing the command line.
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    print(json.dumps(out,indent=2))
