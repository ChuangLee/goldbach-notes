"""Exact interval checks for ALTERNATE. Stdlib. python3 -B alternate.py > alternate.json"""
from fractions import Fraction as Q
from math import isqrt, prod
import json


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def target():
    factors = 37, 211, 307
    assert all(map(prime, factors))
    s = prod(factors)
    lo, hi = Q(3999, 100), Q(40)
    assert 40*lo*(1538-lo) < s < 40*hi*(1538-hi)
    lower = [40, lo, 1538-hi]
    upper = [40, hi, 1538-lo]

    def powers(a, z, j):
        return sum(Q(1, x*x-z)**j for x in a)

    a4 = powers(factors, 1, 4)
    b4 = powers(upper, 0, 4)
    a5 = powers(factors, 0, 5)
    b5 = powers(lower, 1, 5)
    assert a4 < b4 and a5 > b5
    return dict(actual=factors, product=s, actual_sum=sum(factors),
                candidate=["40", "b", "1538-b"], candidate_sum=1578,
                b_open=[str(lo), str(hi)],
                fourth_upper=str(a4-b4), fifth_lower=str(a5-b5))


def nodes(d):
    # The last gap and the first gap can be arbitrarily short.
    for exponent in (1, 3, 5):
        yield [Q(i, d+1)**exponent for i in range(d+2)]
        yield [1-Q(d+1-i, d+1)**exponent for i in range(d+2)]


def coefficient(points, j):
    return 1/prod(points[j]-v for k, v in enumerate(points) if k != j)


def divided(points, t):
    w = [coefficient(points, i) for i in range(len(points))]
    return sum(a*c/(1-a*t) for a, c in zip(points, w))


def experiments():
    trials = 0
    for r in range(1, 6):
        d = 2*r
        for z in nodes(d):
            assert all(coefficient(z[:-1], j) < 0 for j in range(1, d, 2))
            assert all(coefficient(z, j) > 0 for j in range(1, d+2, 2))
            for t in (Q(1, 4), Q(1, 13**2), Q(1, 2**81), Q(7, 9)):
                a = divided(z[:-1], t)
                b = divided(z, t)
                assert a == t**(d-1)/prod(1-t*v for v in z[:-1])
                assert b == a*t/(1-t*z[-1])
                trials += 1
    return dict(pins=[1, 2, 3, 4, 5], kernel_trials=trials)


if __name__ == "__main__":
    print(json.dumps({"three": target(), "alternate": experiments()}, indent=2))
