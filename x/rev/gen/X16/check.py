"""X16. Conditional on supplied bounds for a common pool. No primality test.
python3 x/rev/gen/X16/check.py [bounds.json]   # stdin or file
bands partition all possible prime owners. Each has upper bounds L=sum(1/q),
qmax=max(q), E=sum q D_q(D_q-1). L is an integer or rational string.
"""
from fractions import Fraction
import json
from math import isqrt
import sys


def integer(x):
    if type(x) is not int or x < 0:
        raise ValueError("expected nonnegative integer")
    return x


def occupancy(size, L, qmax, E):
    """Greatest x<=size with x^2 <= L(E+qmax*x). All rounding is outwards."""
    integer(size)
    integer(qmax)
    integer(E)
    if type(L) not in (str, int) or Fraction(L) < 0:
        raise ValueError("expected nonnegative rational upper bound")
    a, b = Fraction(L).as_integer_ratio()
    return min(size, (a*qmax + isqrt((a*qmax)**2 + 4*a*b*E)) // (2*b))


def check(size, bands):
    if not bands or not isinstance(bands, dict):
        raise ValueError("supply bands including zero-cost bands")
    limits = {name: occupancy(size, **b) for name, b in bands.items()}
    merged = occupancy(size, str(sum(Fraction(b['L']) for b in bands.values())),
                       max(b['qmax'] for b in bands.values()), sum(b['E'] for b in bands.values()))
    cap = min(merged, sum(limits.values()))
    return dict(conditional_on="one slot pool, complete disjoint bands, simultaneous upper bounds",
                per_band=limits, merged=merged, unmarked_at_least=size-cap)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        with open(sys.argv[1], encoding="utf-8") as f:
            data = json.load(f)
    else:
        data = json.load(sys.stdin)
    print(json.dumps(check(**data), separators=(",", ":")))
