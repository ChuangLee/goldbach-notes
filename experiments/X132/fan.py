"""X132. Exact finite tests for FAN, MARKS and AVERAGE. Python 3, stdlib."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement
from math import gcd, prod, isqrt
import json

LIMIT = 4096


@lru_cache(maxsize=None)
def atoms(n):
    assert isinstance(n, int) and n > 0
    p, ret = 2, []
    while p*p <= n:
        while n % p == 0:
            ret.append(p)
            n //= p
        p += 1
    if n > 1:
        ret.append(n)
    return tuple(ret)


def pair(n):
    v = atoms(n)
    return prod(p-1 for p in v), prod(p+1 for p in v)


def derivative(n):
    v = Q(n)
    return v*(sum(Q(1, p) for p in atoms(v.numerator))
              - sum(Q(1, p) for p in atoms(v.denominator)))


def exact_lines():
    primes = [n for n in range(2, LIMIT+1) if atoms(n) == (n,)]
    found = {}
    for n in range(1, LIMIT+1):
        f, g = pair(n)
        if f + g == 2*(n+1):
            found[n] = (g-f)//2
    direct = {p*q:p+q for p, q in combinations_with_replacement(primes, 2)
              if p*q <= LIMIT}
    assert found == direct
    total, passes, aliases = 0, 0, []
    for a in range(1, 257):
        for b in range(1, 81):
            if gcd(a, b) != 1:
                continue
            total += 1
            if (Q(a,b) - Q(pair(a)[0], pair(b)[0])).denominator == 1:
                passes += 1
                assert b == 1
    q = Q(1945086,3125)
    assert derivative(q) == 1 and q.denominator != 1
    assert (q-Q(pair(1945086)[0],pair(3125)[0])).denominator != 1
    for s in range(1,LIMIT+1):
        f, g = pair(s)
        a = (s+1)**2-f*g
        n = isqrt(a)
        if len(atoms(s)) != 2 and a == n*n and n >= 4 and n <= s <= n*n//4:
            aliases.append([s,n,f,g,s+1-n,s+1+n])
    assert [63,32,24,128,32,96] in aliases
    return dict(max_s=LIMIT, semiprimes=len(found), rational_inputs=total,
                integrality_passes=passes, derivative_exception=str(q),
                one_product_only=len(aliases), example=aliases[:10])


def H(n,z):
    return prod((1-z/(p*p) for p in atoms(n)),start=Q(1))


def target(n,s,z):
    return Q((s+z)**2 - n*n*z, s*s)


def divided(values,nodes):
    return sum(a/prod(x-y for y in nodes if y!=x) for a,x in zip(values,nodes))


def distribution(n):
    v = [Q(1)]
    for p in atoms(n):
        q = Q(1,p*p)
        v = [a*(1-q)+b*q for a,b in zip(v+[Q(0)],[Q(0)]+v)]
    return v


def probabilities():
    nodes = (Q(1), Q(8,9), Q(5,9), Q(0))
    counts = Counter()
    samples = []
    for a in range(1,1025):
        d = distribution(a)
        vals = [H(a,1-u) for u in nodes]
        assert all(w == sum(p*u**i for i,p in enumerate(d)) for w,u in zip(vals,nodes))
        dd = divided(vals,nodes)
        more = sum(d[3:],Q(0))
        assert dd >= more
        assert (dd == 0) == (len(atoms(a)) <= 2)
        counts[str(len(atoms(a)))] += 1
        if a in (21,27,30,63,105,225,1001,1024):
            samples.append(dict(n=a, atoms=atoms(a), tail=str(more), divided=str(dd)))
    return dict(nodes=list(map(str,nodes)), counts=counts, sample=samples)


def aggregate(p,q,r,t):
    # q < r < t ; r is the intended factor. q and t are the two impostors.
    assert all(atoms(i) == (i,) for i in (p,q,t))
    lam = (Q(1,r*r)-Q(1,t*t))/(Q(1,q*q)-Q(1,t*t))
    assert 0 < lam < 1
    n,s = p+r,p*r
    tested = []
    for z in [Q(i,60) for i in range(61)]:
        a,b = H(p*q,z),H(p*t,z)
        asserted = target(n,s,z)
        assert lam*a+(1-lam)*b == asserted
        assert (lam*a*a+(1-lam)*b*b > asserted**2) == bool(z)
        tested.append(z)
    # z=1/sqrt(2). The variance vanishes iff the rational coefficients
    # of 1 and sqrt(2) both vanish. Compute the two coefficients exactly.
    c = Q(1,q*q)-Q(1,t*t)
    d = -c/(p*p)
    v0 = lam*(1-lam)*(c*c/2 + d*d/4)
    v1 = lam*(1-lam)*c*d/2
    assert v0 > 0 and v0*v0 > 2*v1*v1
    return dict(prime=p, roots=(q,r,t), N=n, product=s,
                weight=str(lam), checks=len(tested), variance_in_Qsqrt2=[str(v0),str(v1)],
                source_pairs=[atoms(p*q),atoms(p*t)],
                genuine=atoms(r)==(r,),
                goldbach=[[i,n-i] for i in range(2,n//2+1)
                          if atoms(i)==(i,) and atoms(n-i)==(n-i,)])


def grids():
    # Build the independent directed moves, then forget their orientation.
    prim = [i for i in range(2,225) if atoms(i) == (i,)]
    entries = []
    for N in [4,10,11,32,46,74,134]:
        moves = [p*(N-p) for p in prim if p <= N-p and N-p in prim]
        assert all(gcd(i,j)==1 for i,j in combinations_with_replacement(moves,2) if i!=j)
        for a,b in [(1,1),(3,7),(39,25),(17,5),(21,33)]:
            start = Q(a,b)
            for m in moves:
                end = start*m
                def lift(x,i):
                    return Q(pair(x.numerator)[i],pair(x.denominator)[i])
                assert lift(end,0)/lift(start,0)==m+1-N
                assert lift(end,1)/lift(start,1)==m+1+N
        entries.append(dict(N=N,rank=len(moves),steps=moves))
    return entries


if __name__=="__main__":
    print(json.dumps(dict(lines=exact_lines(), grids=grids(), probabilities=probabilities(),
                          means=[aggregate(*t) for t in [(3,7,8,11),(3,5,7,11),(11,11,16,19),
                                                         (5,13,17,19),(17,23,26,29)]]),
                     ensure_ascii=False,indent=2))
