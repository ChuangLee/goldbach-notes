"""Learner. Its only observation is whether a word can be executed somewhere."""
from collections import defaultdict
from itertools import product


def grow(width, ask):
    # All primitive actions undo themselves where they can fire. Reversal tests
    # intersection of two image sets without revealing a point or cardinality.
    alphabet = [(a,) for a in range(width)]
    tails = alphabet.copy()
    seed = ()
    cuts = []

    def attempt(start):
        names, rows = [start], []
        future = {}

        def observe(w):
            if w not in future:
                future[w] = tuple(ask(w+t) for t in tails)
            return future[w]

        for u in names:
            row = []
            for letter in alphabet:
                x = u+letter
                if not ask(x):
                    row.append(-1)
                    continue
                hit = None
                for j, v in enumerate(names):
                    if not ask(x+v[::-1]):
                        continue
                    if hit is not None:
                        # Two disjoint hits. Restrict x to the second one.
                        return x+v[::-1], 'intersection'
                    hit = j
                    for t, a, b in zip(tails, observe(x), observe(v)):
                        if a != b:
                            # At least the shared point fails on t. Keep the
                            # nonempty part of the side which still answers.
                            return (x if a else v)+t, 'continuation'
                if hit is None:
                    hit = len(names)
                    names.append(x)
                row.append(hit)
            rows.append(tuple(row))
        return (names, rows), None

    while True:
        value, cause = attempt(seed)
        if cause is not None:
            seed = value
            cuts.append([cause, seed])
        elif len(value[0]) == 1 and len(tails) == width:
            tails += list(product(range(width), repeat=2))
        else:
            names, rows = value
            return names, rows, cuts, len(tails)


def encode(rows, split):
    # One-byte sizes. State 255 means the attempted operation has no output.
    assert len(rows) <= 255
    return bytes([len(rows), len(rows[0]), split] +
                 [x if x >= 0 else 255 for row in rows for x in row])


def decode(data):
    n, m, k = data[:3]
    assert len(data) == 3+n*m and 0 < k < m
    body = [-1 if x == 255 else x for x in data[3:]]
    assert all(x < n for x in body)
    return [tuple(body[i:i+m]) for i in range(0, n*m, m)], k


def action(rows, word):
    t = tuple((i, i) for i in range(len(rows)))
    for a in word:
        t = tuple((i, rows[x][a]) for i, x in t if rows[x][a] >= 0)
    return t


def spellings(rows, pattern):
    # Drop an entire branch after it loses the second point.
    words = defaultdict(list)

    def visit(w, t):
        if len(w) == len(pattern):
            if any(i != j for i, j in t):
                words[t].append(w)
            return
        for a in pattern[len(w)]:
            v = tuple((i, rows[x][a]) for i, x in t if rows[x][a] >= 0)
            if len(v) > 1:
                visit(w+(a,), v)

    visit((), action(rows, ()))
    return words


def shared(data, length=4):
    rows, k = decode(data)
    a, b = range(k), range(k, len(rows[0]))
    left = spellings(rows, ([a, b]*length)[:length])
    right = spellings(rows, ([b, a]*length)[:length])
    for t in sorted(left.keys() & right.keys()):
        for u, v in product(left[t], right[t]):
            yield u, v, t


if __name__ == '__main__':
    from pathlib import Path
    import sys
    data = Path(sys.argv[1]).read_bytes()
    for u, v, t in shared(data):
        print(u, v, len(t), sum(i != j for i, j in t))
