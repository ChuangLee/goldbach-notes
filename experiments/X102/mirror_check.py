"""Exact checks for MIRROR-WORDS. Run python3 -B mirror_check.py."""
from fractions import Fraction as F
from itertools import combinations
import json
from math import comb, factorial, prod


def subset(seq):
    return (a for j in range(len(seq) + 1) for a in combinations(seq, j))


def elementary(w, m):
    return sum(prod(w[i] for i in s) for s in combinations(range(len(w)), m))


def kraw(d, q, m):
    a, b = 1, d
    for r in range(1, m):
        a, b = b, d*b - r*(q-r+1)*a
    return b


def verify_window(table, h, m):
    k = m//2
    seq = [F(0)]*(h-1) + table + [F(0)]*(h-1)
    words = [seq[i:i+h] for i in range(len(seq)-h+1)]
    m0 = len(words)
    loc = range(h)
    def reflect(s):
        return tuple(h-1-i for i in reversed(s))

    def t(s, u=()):
        return sum(prod(w[i] for i in s)*prod(abs(w[j]) for j in u)
                   for w in words) / m0

    plain = F(0)
    signed = F(0)
    for s in combinations(loc, m):
        plain += t(s)*t(reflect(s))
        for u in subset([i for i in loc if i not in s]):
            r = len(u)
            c = sum(F((-1)**(r-j)*comb(r, j), (m+j)**k) for j in range(r+1))
            signed += c*t(s, u)*t(reflect(s), reflect(u))
    anchored = F(0)
    for d in range(m-1, h):
        for g in combinations(range(1,d),m-2):
            u = (0,) + g + (d,)
            anchored += (h-d)*t(u)*t(tuple(d-i for i in reversed(u)))
    plain2, signed2 = F(0), F(0)
    for a in words:
        for b in words:
            w = [x*y for x,y in zip(a, reversed(b))]
            plain2 += elementary(w,m)
            # Exact distribution of (D,Q) by independent ternary thinning.
            counts = {(0,0): F(1)}
            for x in w:
                if not x:
                    continue
                new = {}
                for (d,q),p in counts.items():
                    for key, pr in [((d,q),1-abs(x)),((d+(-1 if x<0 else 1),q+1),abs(x))]:
                        new[key] = new.get(key, F(0)) + p*pr
                counts = new
            assert sum(counts.values()) == 1
            signed2 += sum(p*F(kraw(d,q,m),q**k)
                           for (d,q),p in counts.items() if q)
    assert plain == anchored == plain2/(m0*m0)
    assert factorial(m)*signed == signed2/(m0*m0)
    return dict(h=h, m=m, windows=m0, shape=str(plain), normalized=str(factorial(m)*signed))


def verify_kraw():
    tests=0
    for m in range(2,20,2):
        for q in range(81):
            for a in range(q+1):
                d = q-2*a
                p = kraw(d,q,m)
                coeff = sum((-1)**j*comb(a,j)*comb(q-a,m-j) for j in range(m+1))
                assert p == factorial(m)*coeff
                assert d**m <= 2**m*p+16**m*(m*q)**(m//2)
                tests += 1
    return tests



def without_roughness():
    """A genuine dyadic window where the prime-twist signs are repeated."""
    from math import ceil, exp, fsum, gcd, isqrt, log

    x = 1 << 20
    h = ceil(4*log(x)**3*log(log(x))**2)
    r, s, t, u = 419, 421, 429, 431
    left, right = [r*s, t*u], [5*s*u, 5*r*t]
    gap = left[1] - left[0]
    assert 0 < gap == right[0] - right[1] < h
    assert x//8 <= left[0] <= x//4-h+1
    assert 3*x//4+h-1 <= right[0] <= 15*x//8
    assert x <= left[0]+right[0] < 2*x
    assert prod(left)*prod(right) == (5*r*s*t*u)**2
    ids = [a*b//gcd(a,b)**2 for a,b in zip(left,right)]
    assert ids[0] == ids[1]

    def raw_weight(n):
        rem = n
        primes = []
        for p in range(2,isqrt(n)+1):
            if rem % p == 0:
                rem //= p
                primes.append(p)
                assert rem % p != 0
        if rem > 1:
            primes.append(rem)
        assert len(primes) > 1

        def smooth(s):
            if s <= .3:
                return 1-s
            if s >= .4:
                return 0
            a, b = exp(-1/(.4-s)), exp(-1/(s-.3))
            return (1-s)*a/(a+b)

        return -fsum((-1)**len(q)*smooth(log(prod(q))/log(n)) for q in subset(primes))

    vals = list(map(raw_weight,left+right))
    assert min(map(abs, vals)) > .09
    return dict(X=x, H=h, N=left[0]+right[0], gap=gap, left=left, right=right,
                weights=vals, squarefree_labels=ids)


if __name__ == '__main__':
    exemplar = [F(t,5) for t in [-5, 3, -4, 1, -3, 0, -2, -2, 4, 1, 5]]
    withheld = [F(t,7) for t in [2, 7, -5, 1, 1, -6, -4, 0, 3, -7, 3, -2, -5]]
    print(json.dumps(dict(
        krawtchouk=verify_kraw(),
        dropped_sieve=without_roughness(),
        examples=[verify_window(s,h,m) for s,h in [(exemplar,6),(withheld,7)] for m in (2,4,6)]),
        indent=2))
