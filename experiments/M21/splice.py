"""Only counts at the join survive. A tile stores (00,10,11), with 01 absent."""
from itertools import product
import json
from pathlib import Path
import sys


def mul(p, q):
    a, b, c = p
    x, y, z = q
    return a*x, b*x + c*y, c*z


def run(tiles, word):
    acc = (1, 0, 1)
    for token in word:
        acc = mul(acc, tiles[token])
    return acc


def collision(tiles):
    # Leave out the double clamp, a scalar identity.
    for width in range(1, 5):
        seen = {}
        for letters in product('ABC', repeat=width):
            w = ''.join(letters)
            value = run(tiles, w)
            if value in seen:
                return [w, seen[value]]
            seen[value] = w
    raise ValueError('no return')


def gap(book, word):
    # Keep both boundary readings. Equal joins use the diagonal, crossed
    # joins use the other two entries (upper right is always zero).
    def wrap(w):
        return mul(mul(run(book['tiles'], w[:-1]), middle), book['tiles'][w[-1]])
    middle = run(book['tiles'], word)
    x, y = map(wrap, book['splice'])
    assert x[::2] == y[::2]
    return x[1] - y[1]


def unit(tiles, n):
    # Invert a signed difference of two products, starting at the far end.
    high, _, low = tiles['A']
    alphabet = {1: ('B', 'A'), -1: ('A', 'B'), 0: ('A', 'A')}
    x = 1
    pairs = []
    weight = low ** (n-1)
    for _ in range(n):
        digit, = (k for k in alphabet if (x-k*weight) % high == 0)
        pairs.append(alphabet[digit])
        x = (x-digit*weight)//high
        weight //= low
    assert x == 0
    u, v = map(''.join, zip(*reversed(pairs)))
    a, b = run(tiles, u), run(tiles, v)
    assert a[::2] == b[::2] and a[1]-b[1] == 1
    return dict(words=[u, v], count=sum(s != t for s, t in zip(u, v)),
                open=[a[1], b[1]], shift=run(tiles, u[1:]+u[:1])[1]-run(tiles, v[1:]+v[:1])[1])


def emit(book, left, right):
    # left chooses the M20 graph. right chooses one or two fixed clamps.
    word = ''.join(book['select'][x][y] for x, y in zip(left, right, strict=True))
    return gap(book, word)


def unpack(book, size, live, signal):
    # Recover fired positions from a single integer, without the input word.
    high, _, low = book['tiles']['A']
    value, rem = divmod(signal, book['gain'] * book['tiles']['D'][0]**(size-len(live)))
    if rem or value < 0:
        raise ValueError('outside the response lattice')
    weight = high ** (len(live)-1) if live else 0
    out = []
    for i in live:
        if value % low:
            value -= weight
            out.append(i)
        value //= low
        weight //= high
    if value:
        raise ValueError('unconsumed response')
    return out


def decode(book, tape):
    n = tape['size']
    words = [unpack(book, n, range(n), v) for v in tape['signals']]
    hits = dict.fromkeys(words[0], 0)
    for bit, row in enumerate(words[1:]):
        for j in row:
            hits[j] |= 1 << bit
    return [[i, j] for j, i in hits.items()]


if __name__ == '__main__':
    book, tape = (json.loads(Path(p).read_text()) for p in sys.argv[1:])
    print(json.dumps(decode(book, tape), separators=(',', ':')))
