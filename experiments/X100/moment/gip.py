"""Exact integer witnesses for the GIP and cylinder-intersection notes."""
from fractions import Fraction
from math import comb, prod, isqrt
import json


def majority(h, d):
    q = 1 << h
    m = d // q
    w = 3 * (isqrt(m) + 1)
    lo, hi = max(0, m - w), min(d, m + w)

    def poly(t):
        return (-1) ** lo * prod(2 * j + 1 - 2 * t for j in range(lo, hi))

    row = [poly(t) for t in range(hi - lo + 1)]
    coef = []
    while row:
        coef.append(row[0])
        row = [b - a for a, b in zip(row, row[1:])]
    upper = sum(abs(x) * comb(d, i) for i, x in enumerate(coef))
    for t in range(hi + 1):
        assert poly(t) == sum(x * comb(t, j) for j, x in enumerate(coef))
        if lo <= t <= hi:
            assert poly(t) * (-1) ** t > 0
    den = q ** d
    mass = sum(comb(d, t) * (q - 1) ** (d - t) for t in range(lo, hi + 1))
    return dict(h=h, d=d, lo=lo, hi=hi, poly_degree=hi-lo,
                weight_upper_log2=upper.bit_length(),
                agreement_lower=float(Fraction(mass, den)),
                correlation_lower=float(Fraction(2 * mass - den, den)),
                newton_first3=coef[:3])


def grid(h, b):
    q = 1
    while q ** h < b:
        q += 1
    masks = [tuple((i // q ** j) % q for j in range(h)) for i in range(b)]
    omitted = [sum(x != y for x,y in zip(masks[i], masks[j]))
               for i in range(b) for j in range(i)]
    assert min(omitted) >= 1
    return dict(h=h, b=b, q=q, slots=h*q, pairs=len(omitted),
                min_omitted=min(omitted))


def rank_tail(d, h):
    """Compute the exact GIP expectation and check one product phase family."""
    k = 1 << d
    assert h == 3
    signed_mod = [0] * 7
    signed_truth = 0
    for x in range(k):
        for y in range(k):
            for z in range(k):
                sign = (-1) ** bin(x & y & z).count("1")
                # Each of these summands omits one input group.
                form = x * y + (y ^ z) - 3 * (z & x)
                signed_mod[form % 7] += sign
                signed_truth += sign
    total = k ** h
    assert Fraction(signed_truth, total) == Fraction(3, 4) ** d
    return dict(d=d, h=h, total=total, signed_residues=signed_mod,
                max_abs=float(Fraction(max(map(abs,signed_mod)),total)))


if __name__ == "__main__":
    print(json.dumps(dict(
        counters=[majority(5, d) for d in [256, 1024, 4096, 16384]],
        grid=[grid(5,b) for b in [37, 255]],
        residues=[rank_tail(d, 3) for d in [2, 4, 5]]),
        indent=2))
