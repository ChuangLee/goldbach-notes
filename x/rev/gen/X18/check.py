"""X18 finite identities. Artificial additive log labels, never a Goldbach scan."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod
import json


def subsets(items):
    for k in range(len(items)+1):
        yield from combinations(items,k)


def require(ok, name):
    if not ok:
        raise ValueError(name)


def chi(x):
    # A C^2 finite fixture. The pairing works with any switch.
    u = min(F(1), max(F(0), x-1))
    return u**3*(10+u*(-15+6*u))


def folded(labels, ell, h):
    """Each label is the log of one distinct prime. Equal labels are allowed."""
    h = F(h)
    center = (sum(labels)+ell)/2
    sign = (-1)**len(labels)
    full = plain = twist = middle = hinge = plateau = corner = 0
    primitive = {}  # signed prefixes integrated exactly by their lengths
    for d in subsets(labels):
        m = (-1)**len(d)
        t = center-sum(d)
        sw = chi(t/h)
        full += m*(t-ell)
        plain += m*(t-ell)*sw
        twist += m*sign*t*sw
        middle += m*(t-ell)*(1-sw-chi((ell-t)/h))
        hinge += m*sign*max(0,t-h)
        plateau += m*sign*h*sw
        corner += m*sign*max(0,t-h)*(1-sw)
        if t >= h:
            pos = sum(d)
            primitive[pos] = primitive.get(pos,0)+sign*m
    require(full == (labels[0] if len(labels)==1 else 0), "Lambda")
    require(full == plain-twist+middle, "M0")
    require(hinge == twist+corner-plateau, "H2")
    last = pref = area = 0
    for x,m in sorted(primitive.items()):
        area += pref*(x-last)
        pref += m
        last = x
    area += pref*(center-h-last)
    require(hinge == area, "prefix integral")
    return (plain-twist,middle,hinge)


def switch(labels):
    """Compare the coefficient at each log location, for an arbitrary test."""
    low,high = labels[0],labels[-1]
    inner = labels[1:-1]
    before,after = {},{}
    def add(target, x, m):
        target[x] = target.get(x,0)+m
    for d in subsets(labels):
        add(before,sum(d),(-1)**len(d))
    for b in subsets(inner):
        mu = (-1)**len(b)
        for x,y in [(sum(inner)-sum(b),mu*(-1)**len(inner)),(high+sum(b),-mu)]:
            add(after,x,y)
            add(after,x+low,-y)
    require(before==after,"M5")
    return len(before)


def product_model():
    """Check the M3 lift and diagonalization without any prime estimates."""
    primes = (3,5,7,11)
    coeff = {prod(d):(-1)**len(d)*(1+prod(d)%5) for d in subsets(primes)}
    def square(x):
        return sum(c for d,c in coeff.items() if x%d==0)**2
    def upper(hits):
        return sum((-1)**k*comb(hits,k) for k in range(3))
    period = prod(primes)
    # N=6, q=1. Omit the modulus 3 from the sieve.
    direct = F(0)
    weighted = F(0)
    for x in range(period):
        hits = sum((6-x)%p==0 for p in primes if 6%p)
        require(upper(hits)>=int(hits==0),"upper sieve sign")
        direct += square(x)*upper(hits)
        weighted += square(x)*prod(F(p,p-1) for p in primes if x%p==0)
    expected = F(0)
    for a in subsets(primes):
        prob = prod(F(1 if p in a else p-1,p) for p in primes)
        avail = tuple(p for p in primes if 6%p and p not in a)
        bonf = sum(F((-1)**len(d),prod(p-1 for p in d))
                   for d in subsets(avail) if len(d)<=2)
        expected += square(prod(a))*prob*bonf
    require(direct/period==expected,"conditional CRT")
    norm = {p:F(p-1,p)+F(1,p-1) for p in primes}
    bias = {p:F(1,p-1)/norm[p] for p in primes}
    def g(k):
        return prod(bias[p] for p in primes if k%p==0)
    diag = F(0)
    for k in coeff:
        inner = sum(c*g(d) for d,c in coeff.items() if d%k==0)
        diag += prod(1/bias[p]-1 for p in primes if k%p==0)*inner**2
    require(weighted/period==diag*prod(norm.values()),"tilted diagonalization")
    return dict(period=period, conditional=str(expected), tilted=str(diag))


def log_bounds(x):
    # ln x = 2 atanh((x-1)/(x+1)) with geometric error, 1<x<2.
    z = (x-1)/(x+1)
    k = 8
    lo = 2*sum(z**(2*i+1)/(2*i+1) for i in range(k))
    return lo, lo+2*z**(2*k+1)/((2*k+1)*(1-z*z))


def powers():
    big = F(1,2)-F(3,2)*log_bounds(F(3,2))[0]
    small = -F(1,2)+F(3,2)*log_bounds(F(4,3))[1]
    require(max(big,small)<-F(3,50),"M4 tails")
    require(small/2<-F(1,40),"H3 tail")
    rare,smooth = F(1,2),F(1,200)
    require(rare+smooth<1,"H3 interpolation")
    power = (rare*F(1,40)-smooth)/2
    require(power>F(1,400),"H3 summability")
    return dict(middle="1/100",hinge="1/400",spare_power=str(power),
                min_factor_power=str((1-rare-smooth)/2))


def report():
    cases = [(2,),(1,4),(1,1,3),(2,5,7,17),(1,3,7,8,23),(1,2,3,5,8,13)]
    inputs = 0
    for labels,ell,h in product(cases,(F(1,3),F(1,2)),(1,2,3,5)):
        lo,ml,_ = folded(labels,ell,h)
        hi,mh,_ = folded(labels,ell,2*h)
        require(mh==ml+lo-hi,"dyadic chain")
        inputs += 1
    return dict(folded=inputs, switch=[switch(c) for c in cases if len(c)>1],
                crt=product_model(), rates=powers(),
                scope="finite identities only; M0, H1 and the signed input are not certified")


if __name__ == "__main__":
    print(json.dumps(report(),sort_keys=True,separators=(",",":")))
