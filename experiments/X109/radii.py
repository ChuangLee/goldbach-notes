"""Exact inference from 'some phase works' samples. See RADII.md.
Run: python3 radii.py < example.json
Each [radius, cap] holds for a single common polynomial, with free phases.
A certificate is a list of simultaneous sharp coefficient bounds, low first.
"""
from fractions import Fraction as F
from itertools import combinations
from math import prod
import json
import sys


def value(p, x):
    s = F(0)
    for a in reversed(p):
        s = s*x+a
    return s


def times_linear(p, r):
    # multiply by z+r
    return [a+r*b for a, b in zip([F(0)]+p, p+[F(0)])]


def extremal(nodes):
    """P(-r_i) = (-1)^i cap_i for an ordered basis."""
    p = [F(0)] * len(nodes)
    for i, (r, cap) in enumerate(nodes):
        w = [cap]
        for j, (s, _) in enumerate(nodes):
            if i != j:
                w = times_linear(w, s)
                w = [t / abs(r-s) for t in w]
        p = [a+b for a, b in zip(p, w)]
    return p


def infer(degree, samples):
    """Small tables. Any interpolating basis feasible at all nodes is optimal."""
    if type(degree) is not int or degree < 0:
        raise ValueError('need degree >= 0')
    caps = {}
    for radius, cap in samples:
        r, a = F(radius), F(cap)
        if r <= 0 or a < 0:
            raise ValueError('need radius > 0 and cap >= 0')
        caps[r] = min(a, caps.get(r, a))
    full = sorted(caps.items())
    if len(full) <= degree:
        p = [F(1)]
        for r in caps:
            p = times_linear(p, r)
        # Any multiple works, even if all caps are zero.
        return dict(ray=list(map(str, p)), status="unbounded")
    for nodes in combinations(full, degree+1):
        p = extremal(nodes)
        if all(abs(value(p, -r)) <= cap for r, cap in full):
            return dict(coeff=list(map(str, p)), radii=[str(r) for r, _ in nodes],
                        status="sharp")
    raise ArithmeticError('alternation certificate missing')


def verify(degree, samples, cert):
    """Check upper and matching lower bound without rerunning basis search."""
    if type(degree) is not int or degree < 0:
        return False
    t = {}
    for r, a in samples:
        r, a = F(r), F(a)
        if a < 0 or r <= 0:
            return False
        t[r] = min(a, t.get(r, a))
    if cert["status"] == "unbounded":
        p = list(map(F, cert["ray"]))
        return (len(p) <= degree+1 and all(a > 0 for a in p) and
                all(value(p, -r) == 0 for r in t))
    if cert["status"] != "sharp":
        return False
    p, nodes = list(map(F, cert["coeff"])), list(map(F, cert["radii"]))
    return (len(p) == len(nodes) == degree+1 and min(p) >= 0 and
            nodes == sorted(set(nodes)) and
            all(r in t and value(p, -r) == (-1)**i*t[r] for i, r in enumerate(nodes)) and
            all(abs(value(p, -r)) <= cap for r, cap in t.items()))


if __name__ == "__main__":
    data = json.load(sys.stdin, parse_float=F)
    out = infer(data['degree'], data['samples'])
    assert verify(data['degree'], data['samples'], out)
    print(json.dumps(out, ensure_ascii=False))
