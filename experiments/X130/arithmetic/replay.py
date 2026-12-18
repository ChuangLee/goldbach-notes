"""Finite models. Integers and finite fields are enumerated without random labels."""
from collections import Counter
from itertools import product
from math import gcd, isqrt
import json


def orbits(points, act):
    remaining = set(points)
    counts, examples = Counter(), {}
    while remaining:
        x = start = min(remaining)
        orbit = []
        while x in remaining:
            remaining.remove(x)
            orbit.append(x)
            x = act(x)
        assert x == start
        counts[len(orbit)] += 1
        examples.setdefault(len(orbit), orbit)
    return dict(counts), examples


def isprime(x):
    return x >= 2 and all(x % d for d in range(2, isqrt(x) + 1))


def integer_lift(n, ell, height, zero_sum=True):
    points = []
    for a in product(range(-height, height + 1), repeat=ell):
        if zero_sum and sum(a):
            continue
        for b in range(2, n - 1):
            if any(a):
                valid = gcd(*a, b * (n - b)) == 1
            else:
                valid = isprime(b) and isprime(n - b)
            if valid:
                points.append((b, a))
    counts, examples = orbits(points, lambda x: (x[0], x[1][1:] + x[1][:1]))
    pairs = [b for b in range(2, n - 1) if isprime(b) and isprime(n - b)]
    if zero_sum:
        assert counts.get(1, 0) == len(pairs) and (len(points) - len(pairs)) % ell == 0
    return dict(N=n, ell=ell, H=height, zero_sum=zero_sum, ordered_first_primes=pairs,
                total=len(points), orbits=counts, sample=examples)


def finite_field(k):
    # F3[u] modulo u, u^2+1, u^3-u-1. Integers label the low-to-high base-3 digits.
    replacement = {1: [0], 2: [-1, 0], 3: [1, 1, 0]}[k]
    elements = range(3 ** k)
    digits = [[x // 3 ** i % 3 for i in range(k)] for x in elements]

    def encode(a):
        return sum((c % 3) * 3 ** i for i, c in enumerate(a))

    def sub(a, b):
        return encode([i-j for i, j in zip(digits[a], digits[b])])

    def mul(a, b):
        row = [0] * (2*k-1)
        for i, x in enumerate(digits[a]):
            for j, y in enumerate(digits[b]):
                row[i+j] += x*y
        for i in range(2*k-2, k-1, -1):
            for j, r in enumerate(replacement):
                row[i-k+j] += row[i]*r
        return encode(row[:k])

    square = [mul(x, x) for x in elements]
    cube = [mul(x, square[x]) for x in elements]
    irreducibles = {(a, b) for a, b in product(elements, repeat=2)
                    if sub(square[a], b) not in square}  # discriminant a^2-4b in char 3
    assert len(irreducibles) == len(elements)*(len(elements)-1)//2
    table = []
    for r, s in product(range(3), repeat=2):
        pairs = {(a, b) for a, b in irreducibles if (sub(r,a), sub(s,b)) in irreducibles}
        counts, examples = orbits(pairs, lambda x: (cube[x[0]], cube[x[1]]))
        table.append(dict(q=3**k, target=[2, r, s], total=len(pairs), orbits=counts, sample=examples))
    return table


def main():
    domains = [finite_field(k) for k in (1, 2, 3)]
    for base, even_ext, odd_ext in zip(*domains):
        assert odd_ext['orbits'].get(1, 0) == base['total']
        assert 1 not in even_ext['orbits']
    assert domains[0][0]['total'] == 0 and domains[2][0]['orbits'] == {3:52}
    lifts = [integer_lift(10, 3, 1), integer_lift(10, 3, 1, False), integer_lift(38, 5, 2)]
    print(json.dumps(dict(fields=domains, lifts=lifts), sort_keys=True, separators=(',', ':')))


if __name__ == '__main__':
    main()
