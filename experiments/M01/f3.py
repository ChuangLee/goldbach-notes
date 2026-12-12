"""Dense F3 vectors in two arbitrary-length bit planes. Coordinate 0 is the LSB."""
ZERO = (0, 0)


def unit(i):
    return 1 << i, 0


def neg(v):
    return v[1], v[0]


def add(v, w):
    a, b = v
    c, d = w
    x, y = ~(a | b), ~(c | d)
    return (a & y) | (c & x) | (b & d), (b & y) | (d & x) | (a & c)


def pack(items):
    a = b = 0
    for i, x in enumerate(items):
        x %= 3
        if x == 1:
            a |= 1 << i
        elif x == 2:
            b |= 1 << i
    return a, b


def sparse(v):
    a, b = v
    mask = a | b
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1, (1 if a & bit else -1)
        mask ^= bit


def dot(rule, cols):
    out = ZERO
    for i, s in rule:
        out = add(out, cols[i] if s == 1 else neg(cols[i]))
    return out


def kernel(cols):
    """Stream column dependencies, retaining a triangular change of basis."""
    basis = {}
    for i, v in enumerate(cols):
        r = unit(i)
        while v != ZERO:
            k = max(v).bit_length() - 1
            if v[1] >> k:
                v, r = neg(v), neg(r)
            if k not in basis:
                basis[k] = (neg(v), neg(r))
                break
            w, q = basis[k]
            v, r = add(v, w), add(r, q)
        else:
            yield r
