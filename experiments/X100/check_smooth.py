"""Finite identities for X100 B. No asymptotic tensor solver is timed here."""
import itertools
import json
import math
import random
from collections import Counter
from functools import lru_cache
from math import factorial as fac
from math import prod
from fractions import Fraction as Q


def dft(x, w, inv=False):
    # Closed-form two small transforms, not the one-stage formula.
    m = (1 << w) + 1
    g = pow(4, -1 if inv else 1, m)
    r = 1 << ((w.bit_length() - 1) // 2)
    s = w // r
    assert s*r == w == len(x)
    u = [[sum(x[i+r*j] * pow(g, r*j*h, m) for j in range(s)) *
          pow(g, i*h, m) % m for h in range(s)] for i in range(r)]
    scale = pow(w, -1, m) if inv else 1
    return [scale * sum(u[i][j % s] * pow(g, s*i*(j // s), m)
                        for i in range(r)) % m for j in range(w)]


def network_multiply(a, b):
    assert min(a,b) >= 0
    n = max(1,a.bit_length(), b.bit_length())
    w = 8
    while w*w < 64*n:
        w *= 2
    t = w//4
    base = 1 << t
    def forward(x):
        return dft([(x >> (i*t)) % base for i in range(w)], w)
    values = [x*y % ((1<<w)+1) for x,y in zip(forward(a),forward(b))]
    z = dft(values,w,True)
    out = carry = 0
    for i,x in enumerate(z):
        carry,lo = divmod(x + carry, base)
        out |= lo << (i*t)
    assert carry == 0
    return out


@lru_cache(maxsize=None)
def factors(n):
    assert n > 0
    result = []
    p = 2
    while p*p <= n:
        while n % p == 0:
            n //= p
            result.append(p)
        p += 1
    if n > 1:
        result.append(n)
    return tuple(result)


def eligible(n,allowed,sf=True):
    if n <= 0:
        return False
    ps = factors(n)
    return all(p in allowed for p in ps) and (not sf or len(ps) == len(set(ps)))


def blocks(t,allowed,sf):
    for d in range(1,1 << (2*t)):
        if eligible(d,allowed,sf):
            ps = factors(d)
            if d == 1:
                yield 1,0,0,False
            elif d // ps[-1] < (1 << t):
                yield d,ps[0],ps[-1],d >= 1 << t


def count_witnesses(s,k,allowed,sf=True,ordered=True,greedy=True):
    """Generate local tables and join, without knowing the global factors."""
    t = (s+k-1)//k
    assert max(allowed, default=0) <= 1 << t
    choices = list(blocks(t, allowed, sf))
    out = Counter()
    def visit(i,n,last,can_start):
        if i == k:
            out[n] += 1
            return
        for d,small,top,full in choices:
            if n*d >= (1 << s):
                break
            if d > 1:
                if not can_start:
                    continue
                if ordered and (small < last or (sf and small == last)):
                    continue
            visit(i+1,n*d,top,full if greedy else d>1)
    visit(0,1,0,True)
    return out


def interpolate(values):
    # Newton coefficients at consecutive nonnegative integers
    row = list(values)
    total = [Q(0) for _ in row]
    basis = [Q(1)]
    for i in range(len(values)):
        for j,c in enumerate(basis):
            total[j] += c * row[0]
        row = [b-a for a,b in zip(row,row[1:])]
        nxt = [Q(0) for _ in range(len(basis)+1)]
        for j,c in enumerate(basis):
            nxt[j] -= i*c/(i+1)
            nxt[j+1] += c/(i+1)
        basis = nxt
    return total


def network_moments(a,q,lo,hi,mod,res,deg,lookup,t):
    g = max(1, ((hi-lo).bit_length() + t-1)//t)
    points = [0]*(g*deg+1)
    f = fac(deg)
    for w in range(hi-lo+1):
        y = lo+w
        ways = lookup.get(a+q*y,0)
        if y % mod != res or not ways:
            continue
        blocks = [((w >> (t*i)) % (1 << t)) << (t*i) for i in range(g)]
        for h in range(len(points)):
            points[h] += ways * prod(sum((f//fac(j))*(c*h)**j
                                             for j in range(deg+1)) for c in blocks)
    co = interpolate(points)
    raw = [co[j]*fac(j)/(f**g) for j in range(deg+1)]
    out = [sum(math.comb(j,k)*lo**(j-k)*raw[k] for k in range(j+1))
           for j in range(deg+1)]
    assert all(v.denominator == 1 for v in out)
    return list(map(int,out))


def check():
    rng = random.Random(100)
    mul = 0
    for bits in [1,2,3,4,5,11,16,17,31,63,64,65,128,257,511,1023]:
        top = (1 << bits)-1
        for a,b in [(top,top),(top,0),(top,1)]+[
            (rng.getrandbits(bits), rng.getrandbits(bits)) for _ in range(3)]:
            assert network_multiply(a,b) == a*b
            mul += 1
    results = []
    n_mom = 0
    for s,k,allowed in [(9,3,(2,3,5,7)), (12,3,(5,7,11,13)),
                        (15,3,(7,11,13,17,19,23,29,31))]:
        for sf in (True, False):
            table = count_witnesses(s,k,allowed,sf)
            ref = Counter(n for n in range(1,1<<s) if eligible(n,allowed,sf))
            assert table == ref and max(table.values()) == 1
            cases = []
            for i in range(25):
                q = rng.choice([1,-1,2,3,-5,7,11,17])
                a = rng.randrange(1<<s)
                lo,hi = -min(a,500),min((1 << s)-a,700)
                mod = rng.randrange(1,8)
                res = rng.randrange(mod)
                if i == 0:
                    a,q,lo,hi,mod,res = (35,1,-34,400,2,0)
                elif i == 1:
                    a,q,lo,hi,mod,res = (7,-2,-160,3,1,0)
                deg = 5
                actual = network_moments(a,q,lo,hi,mod,res,deg,table,4)
                valid = [y for y in range(lo,hi+1) if y%mod==res and
                         0 < a+q*y < 1 << s and eligible(a+q*y,allowed,sf)]
                expected = [sum(y**j for y in valid) for j in range(deg+1)]
                assert actual == expected
                n_mom += 1
                if i < 2:
                    cases.append([a,q,lo,hi,mod,res,actual])
            results.append(dict(s=s,k=k,allowed=allowed,squarefree=sf,
                                eligible=len(ref),points=(1<<s)-1,examples=cases))
    variants = []
    for ordered,greedy in ((False,True),(True,False)):
        bad = count_witnesses(12,3,(2,3,5,7,11,13),True,ordered,greedy)
        n = min(n for n,c in bad.items() if c>1)
        variants.append(dict(order=ordered,greedy=greedy,first=n,ways=bad[n]))
    return dict(multiplications=mul, tests=results, progressions=n_mom,
                failure_if_removed=variants)


if __name__ == '__main__':
    print(json.dumps(check(),sort_keys=True,indent=2))
