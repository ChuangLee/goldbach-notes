"""Exhaust monic quadratic and cubic witnesses. Irreducibility is tested by roots."""

from itertools import product
from math import gcd


def character(x, p):
    x %= p
    if x == 0:
        return 0
    return 1 if pow(x, (p-1)//2, p) == 1 else -1


class Extension:
    """F_p[s]/(modulus); constant digits come first. p is prime in the tests."""

    def __init__(self, p, modulus):
        self.p = p
        self.degree = d = len(modulus) - 1
        self.elements = range(p**d)
        digits = [tuple(n // p**i % p for i in range(d)) for n in self.elements]

        def encode(coeffs):
            return sum((c % p) * p**i for i, c in enumerate(coeffs))

        def multiply(a, b):
            coeffs = [0] * (2*d-1)
            for i, ai in enumerate(a):
                for j, bj in enumerate(b):
                    coeffs[i+j] += ai*bj
            for k in range(2*d-2, d-1, -1):
                for j in range(d):
                    coeffs[k-d+j] -= coeffs[k] * modulus[j]
            return encode(coeffs[:d])

        self.neg = [encode(-v for v in a) for a in digits]
        self.add = [[encode(x+y for x, y in zip(a, b)) for b in digits] for a in digits]
        self.mul = [[multiply(a, b) for b in digits] for a in digits]
        self.frob = []
        for x in self.elements:
            y = 1
            for _ in range(p):
                y = self.mul[y][x]
            self.frob.append(y)
        assert [x for x in self.elements if self.frob[x] == x] == list(range(p))


def irreducibles(field, degree, elements):
    """Degree 2 or 3: mark each constant term excluded by any root."""
    assert degree in (2, 3)
    result = set()
    for head in product(elements, repeat=degree-1):
        forbidden = set()
        for x in elements:
            acc = 1
            for c in head:
                acc = field.add[field.mul[acc][x]][c]
            forbidden.add(field.neg[field.mul[acc][x]])
        for c in elements:
            if c not in forbidden:
                result.add(head + (c,))
    return result


def audit_witnesses(field, degree, base_degree=1):
    assert field.degree % base_degree == 0
    ell = field.degree // base_degree
    q = field.p**base_degree
    frob = list(field.elements)
    for _ in range(base_degree):
        frob = [field.frob[x] for x in frob]
    ground = [x for x in field.elements if frob[x] == x]
    assert len(ground) == q
    squares = {field.mul[x][x] for x in ground}

    def base_character(x):
        return 0 if x == 0 else (1 if x in squares else -1)

    ext = irreducibles(field, degree, field.elements)
    base = irreducibles(field, degree, ground)
    q_ext = len(field.elements)
    assert len(ext) == (q_ext**degree-q_ext)//degree  # degrees 2 and 3 are prime
    conjugates = {f: tuple(frob[x] for x in f) for f in ext}
    fixed_marks = {}
    ordered_counts = {}
    odd_unordered = 0
    for half in product(ground, repeat=degree):
        target = tuple(field.add[c][c] for c in half)
        complements = [[field.add[c][field.neg[x]] for x in field.elements] for c in target]
        ordered = rational = diagonal = twisted = 0
        for f, frob_f in conjugates.items():
            if degree == 2:
                g = (complements[0][f[0]], complements[1][f[1]])
            else:
                g = (complements[0][f[0]], complements[1][f[1]], complements[2][f[2]])
            if g in ext:
                ordered += 1
                rational += (f == frob_f)
                diagonal += (f == g)
                twisted += (frob_f == g and tuple(frob[x] for x in g) == f)
        base_count = sum(tuple(row[x] for row, x in zip(complements, f)) in base for f in base)
        survives = gcd(degree, ell) == 1
        assert rational == base_count * survives
        assert diagonal == int(half in base and survives)
        assert (ordered-rational) % ell == 0 and (ordered-diagonal) % 2 == 0
        unordered = (ordered+diagonal)//2
        odd_unordered += unordered % 2
        ordered_counts[half] = ordered
        if ell == degree == 2:
            a, b = half
            two_b = field.add[b][b]
            disc = field.add[field.mul[a][a]][field.neg[field.add[two_b][two_b]]]
            chi_d = base_character(disc)
            eps = base_character(field.neg[1])
            expected_mark = (q-eps)*(q+eps-chi_d)//2
            expected_r = (q_ext*(q_ext-1) if chi_d else q_ext**2-1)//4
            assert (rational, diagonal, twisted, ordered) == (0, 0, expected_mark, expected_r)
            assert (ordered-twisted) % 4 == 0
            assert unordered % 2 == int(chi_d != 0 and q % 8 in (3, 5))
            fixed_marks[chi_d] = twisted
    print(f"q={q} ell={ell} degree={degree} targets={len(ordered_counts)}",
          f"odd_unordered={odd_unordered} min_r={min(ordered_counts.values())}",
          f"max_r={max(ordered_counts.values())}",
          f"twisted_by_chi={dict(sorted(fixed_marks.items()))}" if fixed_marks else "")
    if q == 5 and ell == 2 and degree == 3:
        print("same discriminant 4; R(2*(t^3-t)), R(2*(t^3+t+1)):",
              ordered_counts[0, 4, 0], ordered_counts[0, 1, 1])


def audit_pellet(p, degree):
    counts = [0, 0, 0]  # mu = -1, 0, 1
    for coeffs in product(range(p), repeat=degree):
        roots = []
        repeated = False
        for x in range(p):
            value, derivative = 1, 0
            for c in coeffs:
                derivative = (derivative*x + value) % p
                value = (value*x + c) % p
            if value == 0:
                roots.append(x)
                repeated |= derivative == 0
        if repeated:
            mu = 0
        elif degree == 2:
            mu = 1 if roots else -1
        else:
            mu = 1 if len(roots) == 1 else -1
        if degree == 2:
            a, b = coeffs
            disc = a*a-4*b
        else:
            a, b, c = coeffs
            disc = a*a*b*b-4*b**3-4*a**3*c-27*c*c+18*a*b*c
        assert mu == (-1)**degree * character(disc, p)
        counts[mu+1] += 1
    print(f"Pellet q={p} degree={degree} checked={sum(counts)} mu(-1,0,1)={counts}")


def main():
    for p in (3, 5, 7, 17):
        nonsquare = next(x for x in range(2, p) if character(x, p) == -1)
        field = Extension(p, [-nonsquare, 0, 1])
        audit_witnesses(field, 2)
        if p in (3, 5):
            audit_witnesses(field, 3)
        for degree in (2, 3):
            audit_pellet(p, degree)
    # s^3-s-1 has no root in F_3.
    field = Extension(3, [-1, -1, 0, 1])
    for degree in (2, 3):
        audit_witnesses(field, degree)
    # s^4+s+2 has no linear or irreducible quadratic divisor over F_3.
    # Fixed elements of ninth powering realize F_9 inside F_81.
    audit_witnesses(Extension(3, [2, 1, 0, 0, 1]), 2, base_degree=2)


if __name__ == "__main__":
    main()
