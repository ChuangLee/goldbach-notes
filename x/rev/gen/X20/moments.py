"""Reduce a factor-shape moment to adjacent tests with one exponent equal to 1."""
import argparse
from collections import defaultdict
from fractions import Fraction as F
from math import factorial, prod
import json


def quotient_powers(atoms, prefix=(), squarefree=False):
    """A labelled monomial. None means the row was discarded, () means 1."""
    rest = list(atoms)
    for atom in prefix:
        if atom not in rest:
            return None
        rest.remove(atom)
    if squarefree and len(set(rest)) != len(rest):
        return None
    return tuple(rest)


def exponents(a):
    a = tuple(a)
    if not a or any(type(x) is not int or x <= 0 for x in a):
        raise ValueError("positive integer exponents required")
    return a


def mass(a):
    """Reference simplex mass of t**a, with uniform random ordering."""
    a = exponents(a)
    return F(prod(factorial(x-1) for x in a), factorial(len(a))*factorial(sum(a)-1))


def beta_step(a):
    a = exponents(a)
    if len(a) < 2:
        raise ValueError("no remaining coordinate")
    p, q = a[0], sum(a[1:])
    return F(factorial(p-1)*factorial(q-1), len(a)*factorial(p+q-1))


def adjacent(a):
    """Expand raw t_1**(a_1-1) with t_1=1-sum(t_i,i>1); normalize afterward."""
    a = exponents(a)
    if len(a) < 2:
        raise ValueError("one coordinate has no adjacent test")
    coeff = {tuple(sorted(a[1:])): 1}
    for _ in range(a[0]-1):
        out = defaultdict(int, coeff)
        for k, w in coeff.items():
            for i in range(len(k)):
                new = tuple(sorted(k[:i] + (k[i]+1,) + k[i+1:]))
                out[new] -= w
        coeff = {k:w for k,w in out.items() if w}
    return {k:w * mass((1,)+k) / mass(a) for k,w in sorted(coeff.items())}


def compile_tests(a, depth=0):
    """Return a sum of normalized adjacent defects for M(depth,a)-A(depth+len(a)-1)."""
    if type(depth) is not int or depth < 0:
        raise ValueError("nonnegative integer depth required")
    a = tuple(sorted(exponents(a)))
    out = []
    for i in range(len(a)-1):
        for b, coeff in adjacent(a[i:]).items():
            out.append(dict(depth=depth+i, child=b, coefficient=coeff))
    return dict(omega=depth+len(a), anchor=depth+len(a)-1, exponents=a,
                mass=mass(a), coefficient_norm=sum((abs(t["coefficient"]) for t in out), F(0)),
                tests=out)


def pair_basis(b):
    """T_j((b)) in the odd-index basis by x^k+y^k with x+y=1."""
    exponents((b,))
    powers = [[2], [1]]
    for k in range(2, b):
        row = powers[-1] + [0] * (k//2 + 1 - len(powers[-1]))
        for i, c in enumerate(powers[-2]):
            row[i+1] -= c
        powers.append(row)
    rest = [F(b*c, 2) for c in powers[b-1]]
    out = {}
    for i in reversed(range(len(rest))):
        k = 2*i+1
        v = rest[i] / F(k*powers[k-1][i], 2)
        if v:
            out[k] = v
            for j,c in enumerate(powers[k-1]):
                rest[j] -= v * F(k*c, 2)
    if any(rest) or sum(out.values()) != 1:
        raise ArithmeticError("lost normalization in two-factor reduction")
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exponents", nargs="*", type=int)
    parser.add_argument("--pair", type=int)
    parser.add_argument("--depth", type=int, default=0)
    args = parser.parse_args()
    if args.pair is not None and (args.exponents or args.depth):
        parser.error("--pair takes a single exponent without --depth")
    if args.pair is None and not args.exponents:
        parser.error("pass one or more exponents, or --pair")
    out = pair_basis(args.pair) if args.pair is not None else compile_tests(args.exponents, args.depth)
    print(json.dumps(out, default=str, indent=2))
