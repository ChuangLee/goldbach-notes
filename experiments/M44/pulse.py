"""Commands generated from the two intermediate observations of a shortest path."""
from collections import defaultdict
from itertools import product
from struct import Struct, pack, unpack_from


def bits(x):
    while x:
        yield x & -x
        x &= x-1


def indices(x):
    return [b.bit_length()-1 for b in bits(x)]


def transfers(left, right, hear):
    """One bit per ordered endpoint pair, indexed by the two transient signals."""
    words = defaultdict(int)
    links = 0
    for n, (x, y) in enumerate(product(left, right)):
        if (x ^ y).bit_count() != 6:
            continue
        links += 1
        moves = [a|b for a, b in product(bits(x & ~y), bits(y & ~x))]
        # First exchange d and last exchange e determine the remaining exchange.
        # For each d, add every eligible second observation before the outer product.
        for d in moves:
            second = set()
            for e in moves:
                if not d & e:
                    second.symmetric_difference_update(hear(y ^ e))
            for a, b in product(hear(x ^ d), second):
                words[a, b] ^= 1 << n
    return {key: v for key, v in words.items() if v}, links


def echo(left, right, hear):
    words, links = transfers(left, right, hear)
    n, m = len(left), len(right)

    def rows(t):
        return [(t >> (i*m)) & ((1 << m)-1) for i in range(n)]

    ops = {}
    for (a, b), u in sorted(words.items()):
        if a >= b or (b, a) not in words:
            continue
        x, y = rows(u), rows(words[b, a])
        # Sum the two round trips, transposing the returning map.
        g = tuple(sum(1 << j for j in range(n)
                      if ((x[i] & y[j]).bit_count() + (y[i] & x[j]).bit_count()) % 2)
                  for i in range(n))
        if any(g):
            ops[a, b] = g
    return ops, dict(left=n, right=m, links=links, ordered=len(words),
                     pairs=len(ops), operators=len(set(ops.values())))


def apply(rows, state):
    result = 0
    for i in indices(state):
        result ^= rows[i]
    return result


def chords(ops):
    stars = defaultdict(dict)
    for (i, j), gate in ops.items():
        stars[i][j] = stars[j][i] = gate
    for hub, arms in sorted(stars.items()):
        for a, b in product(sorted(arms), repeat=2):
            if a != b:
                yield (hub, a, b), (arms[a], arms[b])


def basis(ops):
    """Seek a swap and a two-way fork with exactly the same three addresses."""
    for names, (x, y) in chords(ops):
        moved = [i for i, row in enumerate(x) if row]
        if len(moved) != 2 or sum(bool(row) for row in y) != 3:
            continue
        i, j = moved
        r = y[i]
        if r.bit_count() == 1 and y[j] == r and not apply(x, r):
            code = (1 << i, 1 << j, r)
            return names, code, (x, y)
    raise ValueError('no joint swap and fork')


def translate(ops):
    """Use linear combinations of addresses as symbols. Try a shared hub once
    per ordered pair of maps. The order of x's two exchanged states is free."""
    if not ops:
        return []
    n = len(next(iter(ops.values())))
    tables = {g: [apply(g, z) for z in range(1 << n)] for g in set(ops.values())}
    first = {}
    for names, gs in chords(ops):
        first.setdefault(gs, names)
    found = []
    for gs, names in first.items():
        x, y = (tables[g] for g in gs)
        for p in range(1, 1 << n):
            q, r = x[p], y[p]
            if p < q and x[q] == p and r and not x[r] and y[q] == r and y[r] == p ^ q:
                code = p, q, r
                found.append((sum(w.bit_count() for w in code), names, code, gs))
    return sorted(found)


# Two fixed maps, an ordered triple of codewords, up to sixteen physical sites.
HEADER = Struct('<BHHH')


def encode(code, gates):
    n = len(gates[0])
    assert n <= 16 and len(gates[1]) == n
    return HEADER.pack(n, *code) + pack('<'+'H'*(2*n), *gates[0], *gates[1])


def decode(data):
    n, p, q, r = HEADER.unpack_from(data)
    rows = unpack_from('<'+'H'*(2*n), data, HEADER.size)
    return (p, q, r), (rows[:n], rows[n:])


def execute(data, word, start=1):
    code, gates = decode(data)
    names = {apply(code, v): v for v in range(8)}
    assert len(names) == 8
    state = apply(code, start)
    for letter in word:
        state = apply(gates['XY'.index(letter)], state)
    return names[state]


if __name__ == '__main__':
    import sys
    from pathlib import Path
    data = Path(sys.argv[1]).read_bytes()
    for word in sys.argv[2:]:
        print(word, [execute(data, word, v) for v in (1, 2, 4)])
