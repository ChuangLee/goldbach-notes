"""Exact finite height checks and reflected short-kernel test, Python 3.10+."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import gcd, log, cos, sin, pi
import json


def polydiv(a, b):
    assert b[-1] == 1
    a = list(a)
    q = [0] * max(1, len(a) - len(b) + 1)
    for i in range(len(a) - len(b), -1, -1):
        q[i] = t = a[i + len(b) - 1]
        if t:
            for j, v in enumerate(b):
                a[i+j] -= t * v
    return q, a[:len(b) - 1]


@lru_cache(None)
def phi(d):
    p = [-1] + [0] * (d - 1) + [1]
    for s in range(1, d):
        if d % s == 0:
            p, r = polydiv(p, phi(s))
            assert not any(r)
    return p


def height_test(N):
    stats = Counter()
    wrong = None
    for j, n, m in product(range(N), range(1, N), range(1, N)):
        terms = [0] * N
        H = N**3 + j
        for a in range(1, m*N + 1):
            b, r = divmod(H - a*n, m)
            if not r:
                assert b >= 1
                terms[(a-b) % N] += 1
        stats["addresses"] += 1
        stats["solutions"] += sum(terms)
        if n+m == N and gcd(n,m) == 1:
            stats["resonant"] += 1
            terms[(j * pow(n,-1,N)) % N] -= N
        elif any(terms):
            stats["wrong_if_flat"] += 1
            if wrong is None:
                wrong = dict(j=j, n=n, m=m, positive_sum=sum(terms))
        _, rem = polydiv(terms, phi(N))
        assert not any(rem)
    return {"N":N, **stats, "wrong_if_flat_example":wrong}


def f(x):
    return max(0., min(1., 5.-20.*x))


def phase(n):
    p = []
    m = n
    d = 2
    while d*d <= m:
        if m % d == 0:
            m //= d
            if m % d == 0:
                return 0.
            p.append(d)
        d += 1
    if m > 1:
        p.append(m)
    assert p
    a = b = 0.
    for r in range(len(p)+1):
        for c in combinations(p, r):
            s = sum(log(k) for k in c)/log(n)
            a += (-1)**r*f(s)
            b += (-1)**r*(1.-f(1.-s))
    w = a*b
    assert abs(w+(-1)**len(p)*a**2) < 1e-10
    return w


def row_test(N):
    vals = {n: phase(n) for n in range(2, N-1) if gcd(n,N) == 1}
    rows = {pow(n,-1,N): val*vals[N-n] for n,val in vals.items()
            if val and vals[N-n]}
    mass = sum(abs(v) for v in rows.values())
    got = 0.
    for j in range(N):
        s = sum(v*complex(cos(2*pi*((x*j)%N)/N),sin(2*pi*((x*j)%N)/N))
                for x,v in rows.items())
        got += abs(s)**2
    expect = N*sum(v*v for v in rows.values())
    assert abs(got-expect) < max(1,expect)*1e-10
    return dict(N=N, nonzero=len(rows), C0=round(sum(rows.values()),10),
                absolute=round(mass,10), inverse_frequency_L2=round(expect,8))


if __name__ == "__main__":
    print(json.dumps({"height":[height_test(N) for N in [6,9,10,12,15,16,18,23]],
                      "rows":[row_test(N) for N in [210, 994, 2026]]},indent=2))
