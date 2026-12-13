"""X19. Formal log labels, rigorous reference intervals and conditional budgets."""
import argparse
import json
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import comb, factorial


def rational(x):
    if isinstance(x, bool) or not isinstance(x, (str, int, F)):
        raise ValueError("use exact integers or rational strings")
    return F(x)


def subsets(labels):
    for k in range(len(labels) + 1):
        for part in combinations(labels, k):
            yield sum(part, F(0)), (-1) ** k


def hinge(labels, cut):
    return sum(sign * max(F(0), cut - t) for t, sign in subsets(labels))


def row(labels):
    """One squarefree row. Equal formal logs still refer to distinct atoms."""
    labels = sorted(map(rational, labels))
    if not labels or labels[0] <= 0:
        raise ValueError("expected one or more positive labels")
    k = len(labels)
    total = sum(labels)
    weight = hinge(labels, total / 2)
    ans = dict(k=k, weight=weight)
    if k % 2:
        if weight != (total / 2 if k == 1 else 0):
            raise ArithmeticError("complement symmetry")
        return ans
    cut = total / 2 - labels[-1]
    peeled = (labels[0] if k == 2 else 0) - 2 * hinge(labels[:-1], cut)
    x, y, *rest = labels
    pos = neg = F(0)
    witness = None
    for b, sign in subsets(rest):
        c = sum(rest, F(0)) - b
        height = max(F(0), min(x, (x + y - abs(b - c)) / 2))
        if sign == 1:
            pos += height
            if height and b <= c and k >= 6:
                if not (total / 4 < b <= c < total / 2 and c - b < x + y):
                    raise ArithmeticError("balanced support")
                witness = [b, c]
        else:
            neg += height
    if weight != peeled or weight != pos - neg:
        raise ArithmeticError("largest and two smallest folds disagree")
    if k == 4 and weight != -min(2 * x, max(0, total - 2 * labels[-1])):
        raise ArithmeticError("four factors")
    if k >= 6 and weight > 0 and not witness:
        raise ArithmeticError("positive row has no admissible pair")
    return dict(ans, peeled_cut=cut, positive=pos, negative_cost=neg, witness=witness)


@lru_cache(None)
def eta(s, terms):
    """Euler transform. Each inner sum is in [0,1] by the Gamma integral."""
    lower = sum(sum(F((-1) ** i * comb(j, i), (i + 1) ** s) for i in range(j + 1))
                / 2 ** (j + 1) for j in range(terms))
    return lower, lower + F(1, 2 ** terms)


@lru_cache(None)
def pi_bounds(terms):
    def atan_inv(x):
        a = sum(F((-1) ** j, (2*j + 1) * x ** (2*j + 1)) for j in range(terms))
        b = a + F((-1) ** terms, (2*terms + 1) * x ** (2*terms + 1))
        return min(a, b), max(a, b)
    a, b = atan_inv(5)
    c, d = atan_inv(239)
    return 16*a - 4*d, 16*b - 4*c


def reference(k, terms=40):
    """Enclose the simplex integral via the finite eta expansion of (H)."""
    if type(k) is not int or k < 2 or k % 2 or type(terms) is not int or terms < 1:
        raise ValueError("use an even k >= 2 and a positive truncation")
    p, q = pi_bounds(terms)
    lower = upper = F(0)
    for j in range(k // 2):
        power = k - 2 - 2*j
        a, b = eta(2*j + 1, terms)
        a *= p ** power / factorial(power + 1)
        b *= q ** power / factorial(power + 1)
        if (k // 2 + 1 + j) % 2:
            a, b = -b, -a
        lower += a
        upper += b
    return lower, upper


def tail_powers(sparse=F(1, 2), count=F(1, 50)):
    """Interpolate (3), then pay (2), Cauchy and the sum over j in (4)."""
    sparse, count = rational(sparse), rational(count)
    smooth = 1 - sparse - count
    gain = sparse * F(3, 100) - count / 2
    minimum = smooth / 2
    if min(sparse, smooth, count, gain, minimum - gain) <= 0:
        raise ValueError("no joint geometric gain in K, h/L and the smallest factor")
    return dict(K=count / 2, h_over_L=gain, a_over_h=minimum)


def enclose(bounds, scale=10**8):
    """Outward rounding in units of 1/scale."""
    a, b = bounds
    return [(scale * a) // 1, -((-scale * b) // 1)]


def budget(two="1/8", rest="1/8"):
    """Inputs are assumed upper bounds for the two limsup excesses in (A)."""
    a, b = rational(two), rational(rest)
    x, y = reference(2)
    u, v = reference(4)
    tail = F(1, 2) - y - v, F(1, 2) - x - u
    lower = 1 + 2 * (u - a - b)
    return dict(inputs_assumed=dict(two=a, signed_ge6=b), scale=10**8,
                reference_2=enclose((x, y)), reference_4=enclose((u, v)),
                reference_ge6=enclose(tail),
                conditional_G_over_SX_floor=(10**8 * lower) // 1,
                positive_margin=lower > 0)


def box_budget():
    """Prove the positive layer cap and test a redistributed fake against it."""
    x, y = reference(2)
    u, v = reference(4)
    a, b = reference(6)
    p = pi_bounds(10)[1]
    # Bound every integer k >= 14, including unused parities, by a geometric sum.
    tail = p**14 / (4 * 13 * factorial(14)) / (1 - p / 15)
    plus = b + reference(10)[1] + tail
    margin = 2 * (1 - F(9, 8)*y - 4*plus - F(1, 100))
    old = 1 + F(1, 2)/b
    mix = (1 + (F(3, 8) + F(15, 16)*u)/b,
           1 + (F(3, 8) + F(15, 16)*v)/a)
    return dict(scale=10**8, positive_reference_ceiling=-((-10**8 * plus) // 1),
                conditional_G_over_SX_floor=(10**8 * margin) // 1,
                six_only_breaches_cap=old > 4, mixed_six=enclose(mix),
                mixed_within_cap=1 + F(1, 8)/x < 4 and 0 < mix[0] < mix[1] < 4)


def report():
    return dict(model=budget(), boxes=box_budget(), powers=tail_powers(),
                formal_rows=[row(t) for t in ([1, 2], [1, 2, 3, 4], [1]*6, [1]*5+[3])])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--row", nargs="+", metavar="LABEL")
    mode.add_argument("--layer", type=int, metavar="K")
    mode.add_argument("--excess", nargs=2, metavar=("TWO", "GE6"))
    mode.add_argument("--powers", nargs=2, metavar=("SPARSE", "COUNT"))
    args = parser.parse_args()
    if args.row:
        out = row(args.row)
    elif args.layer is not None:
        out = dict(k=args.layer, scale=10**8, reference=enclose(reference(args.layer)))
    elif args.excess:
        out = budget(*args.excess)
    elif args.powers:
        out = tail_powers(*args.powers)
    else:
        out = report()
    print(json.dumps(out, default=str, ensure_ascii=False, indent=2))
