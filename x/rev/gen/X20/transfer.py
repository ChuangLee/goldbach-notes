"""Exact arithmetic for the X20 transfer. No prime data or fitted parameters."""
import argparse
import importlib.util
import json
from fractions import Fraction as F
from functools import lru_cache
from math import factorial
from pathlib import Path

_source = Path(__file__).resolve().parents[1] / "X19" / "layers.py"
_spec = importlib.util.spec_from_file_location("x19_layers", _source)
layers = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(layers)

# Merely a candidate polynomial. The residual below certifies it from scratch.
Q = tuple(F(v, 10**6) for v in
          (2000000, -772589, 1071035, -530215, 366295, -203806, 109513,
           -60438, 30814, -16093, 8222, -4146, 2110))
SCALE = 10**8


def convolve(a, b):
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def norm(a):
    return sum(map(abs, a), F(0))


def ceil_scaled(x):
    return -((-SCALE * x) // 1)


def floor_scaled(x):
    return SCALE * x // 1


@lru_cache(None)
def kernel():
    """p(z) = 1/2 + C(z)/z. Enclose coefficients through c_14."""
    mid = [F(1, 2)] + [F(0)] * 13
    radii = [F(0)] * len(mid)
    for k in range(2, 15, 2):
        a, b = layers.enclose(layers.reference(k), 10**11)
        mid[k-1], radii[k-1] = F(a+b, 2*10**11), F(b-a, 2*10**11)
    # For unused integer k>=15, |c_k| <= pi^k / (4(k-1)k!).
    p = layers.pi_bounds(10)[1]
    tail = p**15 / (4 * 14 * factorial(15)) / (1 - p/16)
    return tuple(mid), tuple(radii), tail


def residual(poly, target, truncate=None):
    """Upper bound on l1 norm. Truncation means equality modulo z^truncate."""
    mid, radii, tail = kernel()
    prod = convolve(poly, mid)
    n = max(len(target), len(prod)) if truncate is None else truncate
    prod += [F(0)] * max(0, n-len(prod))
    for i, x in enumerate(target[:n]):
        prod[i] -= x
    error = norm(convolve(list(map(abs, poly)), radii)[:n])
    return norm(prod[:n]) + error + (norm(poly)*tail if n > len(mid) else 0)


def seven():
    """Exact triangular inverse bounded by a Neumann series in Q[z]/(z^7)."""
    u = convolve(Q, [(-1)**j for j in range(7)])[:7]
    err = residual(u, [1], truncate=7)
    if err >= 1 or norm(u)*err/(1-err) >= min(map(abs, u)):
        raise ArithmeticError("inverse sign is not certified")
    if any(x*(-1)**j <= 0 for j, x in enumerate(u)):
        raise ArithmeticError("unexpected alternating sign")
    bound = norm(u)/(1-err)
    return dict(length=7, inverse_norm_ceiling=ceil_scaled(bound),
                residual_ceiling=ceil_scaled(err), signs="+-+-+-+",
                conditional_floor=floor_scaled(2 - F(3, 2) - bound/80))


def same_layer(distance=7, anchor="3/2", cost="1/100"):
    if type(distance) is not int or distance < 1 or distance % 2 == 0:
        raise ValueError("use a positive odd distance")
    anchor, cost = map(layers.rational, (anchor, cost))
    if anchor < 0 or cost < 0:
        raise ValueError("expected nonnegative upper bounds")
    u = convolve(Q, [(-1)**j for j in range(distance)])
    if any(x*(-1)**j <= 0 for j, x in enumerate(u)):
        raise ArithmeticError("incorrect direction")
    err = residual(u, [1] + [0]*(distance-1) + [1])
    lower = 2 - anchor - norm(u)*cost - 3*err
    return dict(mark=distance, last_depth=len(u)-1, assumed_anchor=str(anchor),
                assumed_one_sided_cost=str(cost), norm_ceiling=ceil_scaled(norm(u)),
                residual_ceiling=ceil_scaled(err), conditional_floor=floor_scaled(lower),
                positive_margin=lower > 0, scale=SCALE)


def flat():
    """Off-constant norm of p/(1+z). Only k divisible by 4 enter."""
    mid, rad, tail = kernel()
    s = 2*(sum(abs(mid[i])+rad[i] for i in (3, 7, 11)) + tail)
    if s >= F(1, 2):
        raise ArithmeticError("no strict dominance")
    return dict(off_constant_ceiling=ceil_scaled(s), diagonal=SCALE//2)


def all_distances():
    """Invert b=p/(1+z) in l1. Odd anchors use an upper bound, even ones a lower."""
    mid, rad, _ = kernel()
    b, r = [F(1, 2)], [F(0)]
    value, cost = -F(1, 2), F(0)
    for i in range(1, len(mid), 2):
        value += mid[i]
        cost += rad[i]
        b.extend([value, -value])
        r.extend([cost, cost])
    pi = layers.pi_bounds(10)[1]
    rest = 2*pi**16 / (4*15*factorial(16)) / (1-pi/17)**2
    prod = convolve(Q, b)
    prod[0] -= 1
    error = norm(prod) + norm(Q)*(norm(r)+rest)
    if error >= 1:
        raise ArithmeticError("inverse not certified")
    size = norm(Q)/(1-error)
    return dict(residual_ceiling=ceil_scaled(error), inverse_norm_ceiling=ceil_scaled(size),
                retained_floor=floor_scaled(1-size/6))


def phase(values):
    """A formal parity amplitude by marked depth, held constant past the last row."""
    a = list(map(layers.rational, values))
    if not a or any(abs(x) > 1 for x in a):
        raise ValueError("supply amplitudes in [-1,1]")
    # A_j=1-(-1)^j a_j, E_j,k=c_k(1+(-1)^j a_j).
    # For k=2 the forbidden one-sided drift is c2 (a_j-a_{j+1})_+.
    c2 = layers.reference(2)[0]
    defect = [max(F(0), x-y) for x,y in zip(a, a[1:])]
    k2 = [floor_scaled(c2*x) for x in defect]
    return dict(A0=str(1-a[0]), A7=str(1+a[min(7, len(a)-1)]),
                scale=SCALE, k2_cost_floor=k2, formal=True)


def report():
    return dict(scale=SCALE, flat=flat(), all_distances=all_distances(), triangular=seven(),
                one=same_layer(1, cost="1/16"), seven=same_layer(),
                parity=phase([1, 1]), boundary_jump=phase([1, 0]),
                gradual=phase([F(7-j, 7) for j in range(8)]))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    group = ap.add_mutually_exclusive_group()
    group.add_argument("--phase", nargs="+")
    group.add_argument("--cost", nargs=3, metavar=("ODD_DISTANCE", "ANCHOR", "PER_DEPTH"))
    a = ap.parse_args()
    if a.phase:
        out = phase(a.phase)
    elif a.cost:
        out = same_layer(int(a.cost[0]), *a.cost[1:])
    else:
        out = report()
    print(json.dumps(out, ensure_ascii=False, indent=2))
