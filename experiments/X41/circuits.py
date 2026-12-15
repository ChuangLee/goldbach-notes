"""Odd square subproducts in a single reflected column, and a separate verifier."""
from math import log, isqrt
import json
import random

TARGETS = [16384,65536,262346,524288,524314,1048608,2097152,2097234]
TEST = [1048598, 1048612, 1048634,2097206]


def sieve(n):
    f = list(range(n+1))
    for p in range(2,isqrt(n)+1):
        if f[p]==p:
            for i in range(p*p,n+1,p):
                if f[i]==i:
                    f[i]=p
    return f


def rows(n,f):
    # Discovery can see the factors. Each proof is checked again without
    # a factorization or a primality test of b.
    table = []
    for a in range(n//4+1, n-n//4):
        p = f[a]
        q = a//p
        if p>=q or q!=f[q]:
            continue
        b = n-a
        if f[b]**4<=n or isqrt(b)**2==b:
            continue
        t,primes = b,[]
        while t>1:
            primes.append(f[t])
            t //= f[t]
        table.append((p,q,b,tuple(primes)))
    return table


def pack(table):
    # Symmetric difference of row lists is the back-substitution certificate.
    used,proofs = set(),[]
    order = sorted(range(len(table)),key=lambda j: -table[j][0])
    for iteration in range(4):
        if iteration:
            random.Random(4100+iteration).shuffle(order)
        before = len(proofs)
        pivots = {}
        for j in order:
            if j in used:
                continue
            atoms,trail = set(),{j}
            for p in table[j][3]:
                atoms ^= {p}
            while atoms:
                u = max(atoms)
                if u not in pivots or not pivots[u][1].isdisjoint(used):
                    pivots[u] = (atoms,trail)
                    break
                v,t = pivots[u]
                atoms ^= v
                trail ^= t
            if not atoms and len(trail)%2:
                assert used.isdisjoint(trail)
                proofs.append(sorted(trail))
                used.update(trail)
        if len(proofs)==before:
            break
    return proofs


def isprime(n):
    return n>1 and all(n%i for i in range(2,isqrt(n)+1))


def verify(n,witnesses):
    # Public data: a factorization of a, a tiny initial sieve of b, and integer products.
    seen = set()
    floor = 0.
    for row in witnesses:
        assert len(row)%2==1
        t = 1
        bound = []
        for p,q in row:
            a = p*q
            b = n-a
            assert p<q and isprime(p) and isprime(q)
            assert n<4*a<3*n and a not in seen
            assert isqrt(b)**2!=b and all(b%d for d in range(2,isqrt(isqrt(n))+1))
            seen.add(a)
            bound.append(log(p)*log(n)/4)
            t *= b
        assert isqrt(t)**2==t
        floor += min(bound)
    return floor


def run(n,f):
    table = rows(n,f)
    proofs = pack(table)
    witnesses = [[[table[j][0],table[j][1]] for j in g] for g in proofs]
    value = verify(n,witnesses)
    dd = 0.
    for a in range(n//4+1,n-n//4):
        p,r = f[a],f[n-a]
        q,s = a//p,(n-a)//r
        if p<q and f[q]==q and r<s and f[s]==s:
            dd += log(p)*log(r)
    assert value<=dd+1.e-8
    shapes = [[len(table[j][3]) for j in g] for g in proofs]
    assert all(s.count(2)%2==1 and 1 not in s for s in shapes)
    mixed = [j for j,s in enumerate(shapes) if 3 in s]
    return dict(N=n,eligible=len(table),groups=len(proofs),mixed=len(mixed),
                certified=round(value,8),DD=round(dd,8),fraction=round(value/dd,7),
                first_mixed=witnesses[mixed[0]] if mixed else None,
                witnesses=witnesses)


if __name__=='__main__':
    assert __debug__
    f = sieve(max(TARGETS+TEST))
    out = [run(n,f) for n in TARGETS+TEST]
    # No row may be credited twice, even when two square tests are individually valid.
    case = next(r for r in out if r['groups'])
    try:
        verify(case['N'],case['witnesses'][:1]*2)
    except AssertionError:
        pass
    else:
        raise ValueError('duplicate accepted')
    print(json.dumps(dict(reference=out[:len(TARGETS)],held=out[len(TARGETS):]),
                     separators=(',',':')))
