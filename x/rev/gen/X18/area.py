"""Lower envelope of a signed prefix integral. Rational log labels only.

rows = [log(d), upper bound on mu(d) T_d], in consistent units.
omitted = uniform upper bound on the total missing hinge area over [lo,hi].
Specify zero explicitly for a complete table. Real log labels require
separate rounding bounds. A computed minimum only concerns the supplied data.
"""
from fractions import Fraction as Q
import json
import sys


def rational(x):
    if type(x) not in (int,str,Q):
        raise ValueError("use exact integers or rational strings")
    return Q(x)


def minimum(rows, lo, hi, omitted):
    lo,hi,omitted = map(rational,(lo,hi,omitted))
    if not 0 <= lo <= hi:
        raise ValueError("expected 0 <= lo <= hi")
    changes = {lo:Q(0), hi:Q(0)}
    for position,jump in rows:
        t = rational(position)
        if t < 0:
            raise ValueError("log(d) must be nonnegative")
        change = rational(jump)
        if t <= hi:
            changes[t] = changes.get(t,0)+change
    area,slope,last = omitted,Q(0),Q(0)
    best = None
    for x,jump in sorted(changes.items()):
        area += slope*(x-last)
        last = x
        if x >= lo and (best is None or area < best["upper"]):
            best = dict(at=x,upper=area,left=slope,right=slope+jump)
        slope += jump
    return best


if __name__ == "__main__":
    print(json.dumps(minimum(**json.load(sys.stdin)),default=str,sort_keys=True))
