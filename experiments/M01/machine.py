"""M01. A port consists of two products of subset sums, written as bit masks."""
from itertools import combinations, combinations_with_replacement, product
from math import prod
from random import Random

from f3 import ZERO, add, neg, pack, sparse, unit


def inputs(n, count, lo, hi, seed):
    rng = Random(seed)
    return [tuple(rng.randint(lo, hi) for _ in range(n)) for _ in range(count)]


def sums(x):
    return [sum(t for i, t in enumerate(x) if m >> i & 1)
            for m in range(1 << len(x))]


def grammar(n, depth):
    for d in range(1, depth + 1):
        for a, b in combinations(combinations_with_replacement(range(1, 1 << n), d), 2):
            # Common factors yield identical addresses after scale removal.
            if set(a).isdisjoint(b):
                yield a, b


def run(port, values):
    return tuple(prod(values[m] for m in word) for word in port)


def raw(n, seed, scramble=False):
    """Two random additive tags per multiplicative generator, encoded as 0..8."""
    rng = Random(seed)
    t = bytearray(n + 1)
    if scramble:
        for i in range(2, n + 1):
            t[i] = rng.randrange(9)
        return t
    factor = [0] * (n + 1)
    for i in range(2, n + 1):
        if factor[i]:
            a, b = t[factor[i]], t[i // factor[i]]
            t[i] = (a + b) % 3 + 3 * ((a // 3 + b // 3) % 3)
        else:
            t[i] = rng.randrange(9)
            for j in range(i*i, n+1, i):
                factor[j] = i
    return t


DIFF = [[(a - b) % 3 + 3 * ((a // 3 - b // 3) % 3) for a in range(9)]
        for b in range(9)]


def address(a, b, t):
    row = DIFF[t[a + b]]
    return 9 * row[t[a]] + row[t[b]]


def batch(ports, xs, seed, scramble=False):
    t = raw(2 * max(map(sum, xs)) ** max(len(a) for a, b in ports), seed, scramble)
    cols = [bytearray() for _ in ports]
    for x in xs:
        vals = sums(x)
        for col, port in zip(cols, ports):
            a, b = run(port, vals)
            col.append(address(a, b, t))
    return cols


def gates():
    for m in product((0, 1, -1), repeat=4):
        if next((v for v in m if v), 0) == 1:
            yield m


def table(m):
    return bytes(sum(m[2*i+j] * a[i] * a[j+2] for i in range(2) for j in range(2)) % 3
                 for a in ((x % 3, y % 3, x // 3, y // 3) for x in range(9) for y in range(9)))


def evaluate(data, lut):
    trans = bytes(lut).ljust(256, b'\0')
    return [pack(col.translate(trans)) for col in data]


def relearn(data, rules):
    """Release all 81 entries and learn the lookup table from just the rules."""
    eye = [unit(i) for i in range(81)]
    def rows():
        for rule in rules:
            for states in zip(*(data[i] for i, _ in rule)):
                v = ZERO
                for (_, sign), j in zip(rule, states):
                    v = add(v, eye[j] if sign == 1 else neg(eye[j]))
                yield v
    # Row reduction with the same bit planes, then solve for each free column.
    piv = {}
    for v in rows():
        while v != ZERO:
            k = max(v).bit_length() - 1
            if v[1] >> k:
                v = neg(v)
            if k not in piv:
                piv[k] = neg(v)
                break
            v = add(v, piv[k])
    for i in sorted(set(range(81)) - piv.keys()):
        vals = [0] * 81
        vals[i] = 1
        for j in sorted(piv):
            vals[j] = sum(vals[k] * c for k, c in sparse(piv[j])) % 3
        yield bytes(vals)
