"""The finite X48 question, independent of its producer and saved pass flags."""

from collections import Counter
from fractions import Fraction
from math import isqrt


SMALL = [64, 86, 100, 210, 312, 432, 630, 770, 1610, 2246, 8128, 13566, 40018]
TRANSFER = [2**25 + 2*(877*i + 643) for i in range(6)] + [
    a + offset for a in (11**8, 13**8, 311**3) for offset in (-1, 1)]
BOUNDARY = [1260, 1262, 65536]
STEP = 210


def window(n):
    return range(n//3 + 1, (2*n + 2)//3)


def comparison(table):
    """Report both sides and the ordered PP count. Only true addresses give Goldbach PP."""
    p, h, s, _ = map(sum, table)
    sp, sh, ss, _ = table[2]
    left = Fraction(sp - sh, sp + sh + ss)
    right = Fraction(p - h, p + h + s) + Fraction(1, 50)
    return left, right, table[0][0]


def rotation(n):
    """Each k-cycle contributes k-1 steps of +210 and one of -(k-1)*210."""
    length = len(window(n))
    q, r = divmod(length, STEP)
    sizes = [(STEP - r, q), (r, q + 1)]
    fixed = sum(count for count, k in sizes if k == 1)
    square = sum(count * k * (k - 1) * STEP**2 for count, k in sizes)
    return fixed, square


def direct(n):
    """Rebuild small windows from integers. Rotate either one address or the whole pair."""
    def label(x):
        for d in range(2, isqrt(x) + 1):
            if x % d == 0:
                return 1 if d**3 > n else 2 if d**8 > n else 3
        return 0

    tags = {x: label(x) for x in range(n) if n < 3*x < 2*n}
    assert list(tags) == list(window(n))
    index = list(tags)
    shift = {}
    for offset in range(STEP):
        group = index[offset::STEP]
        shift.update(zip(group, group[1:] + group[:1]))
    assert sorted(shift.values()) == index

    def observe(pairs):
        labels = Counter()
        fixed = linear = square = 0
        for x, y in pairs:
            labels[tags[x], tags[y]] += 1
            d = x + y - n
            fixed += d == 0
            linear += d
            square += d*d
        assert linear == 0
        return [[labels[i, j] for j in range(4)] for i in range(4)], fixed, square

    real = observe((n-x, x) for x in index)
    moved = observe((n-x, shift[x]) for x in index)
    joint = observe((n-shift[x], shift[x]) for x in index)
    assert real == joint and real[1:] == (len(index), 0)
    assert moved[1:] == rotation(n)
    sums = Counter(n-x + shift[x] for x in index if tags[n-x] == tags[shift[x]] == 0)
    assert sum(sums.values()) == moved[0][0][0]
    return dict(N=n, real=real[0], rot210=moved[0],
                rotated_PP_sums={str(k): v for k, v in sorted(sums.items())})
