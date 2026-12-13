"""Finite translate certificate for binary sets. No prime or one-point count input.

Input JSON: {"length":M, "offsets":[...], "upper":{"h":C_h,...}}.
C_h bounds unordered pairs at positive distance h. Extra distances are ignored.
"""
from collections import Counter
import json
import sys


def spectrum(offsets):
    a = sorted(offsets)
    if not a or any(type(t) is not int for t in a) or len(set(a)) != len(a):
        raise ValueError("expected distinct integer offsets")
    if len(a) == a[-1]-a[0]+1:
        return Counter({i:len(a)-i for i in range(1,len(a))})
    return Counter(x-y for i,x in enumerate(a) for y in a[:i])


def required(n, teeth, windows):
    """Ordered collisions forced by n * teeth hits in windows boxes."""
    k,r = divmod(n*teeth, windows)
    return windows*k*(k-1) + 2*r*k


def certificate(length, offsets, upper):
    if type(length) is not int or length < 1:
        raise ValueError("expected positive lattice length")
    dist = spectrum(offsets)
    v = length + max(offsets)-min(offsets)
    h = len(offsets)
    budget = 0
    for lag,mult in dist.items():
        if lag >= length:
            continue
        u = upper.get(lag)
        if type(u) is not int or u < 0:
            raise ValueError("missing or invalid pair bound at lag %s" % lag)
        budget += 2*mult*min(length-lag, u)
    lo,hi = 0,length+1
    while hi-lo > 1:
        n = (lo+hi)//2
        if required(n,h,v) <= budget:
            lo = n
        else:
            hi = n
    return dict(cap=lo, budget=budget, windows=v, teeth=h,
                next_cost=required(hi,h,v) if hi <= length else None)


if __name__ == "__main__":
    data = json.load(sys.stdin)
    print(json.dumps(certificate(data["length"], data["offsets"],
                                 {int(k):v for k,v in data["upper"].items()})))
