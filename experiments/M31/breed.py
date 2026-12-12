"""Read a three-bit operation off the interference of odd sets of letters."""
from itertools import combinations
from pathlib import Path
import json
import sys

from board import indices, load, mix


def span(generators):
    return [mix(i, generators) for i in range(1 << len(generators))]


def candidates():
    # Toggle pairs of slots relative to slot zero.
    for size in range(1, 32):
        for slots in combinations(range(1, 32), size):
            yield sum(1 << i for i in slots)


def breed(board):
    hidden = span(board.hidden)
    letters = board.words[::8]

    def address(x):
        return mix(x ^ (1 ^ (x.bit_count() & 1)), letters)

    def displacement(x):
        y = address(x)
        return hidden.index(y ^ board.rewrite(y))

    # Each sample combines the anchor with two other singleton letters.
    tensor = [[0]*32 for _ in range(32)]
    for i, j in combinations(range(1, 32), 2):
        v = displacement((1 << i) | (1 << j))
        tensor[i][j] = tensor[j][i] = v

    def quadratic(x):
        v = 0
        for i, j in combinations(indices(x), 2):
            v ^= tensor[i][j]
        return v

    def cross(x, y):
        return quadratic(x ^ y) ^ quadratic(x) ^ quadratic(y)

    left, right = [], []
    for x in candidates():
        if quadratic(x) or any(cross(x, y) for y in left):
            continue
        if x not in span(left):
            left.append(x)
        if len(left) == 3:
            break

    # Require quiet inputs in isolation and all distinct replies to a nonzero partner.
    for x in candidates():
        if quadratic(x) or any(cross(x, y) for y in right):
            continue
        if all(len({cross(a, x ^ b) for a in span(left)}) == 8 for b in span(right)):
            right.append(x)
        if len(right) == 3:
            break
    assert len(left) == len(right) == 3
    origin = address(0)
    axes = [address(w) ^ origin for w in left+right] + board.hidden
    assert len(set(span(axes))) == 512
    table = [[displacement(a ^ b) for b in span(right)] for a in span(left)]
    assert table == [[cross(a, b) for b in span(right)] for a in span(left)]
    return dict(zero=hex(origin), axes=list(map(hex, axes)),
                left=[list(indices(i)) for i in left], right=[list(indices(i)) for i in right],
                tensor=tensor, table=table)


if __name__ == '__main__':
    folder = Path(sys.argv[1])
    info = breed(load(folder))
    (folder/'frame.json').write_text(json.dumps(info, separators=(',', ':'))+'\n')
    print(info['left'], info['right'])
    for row in info['table']:
        print(''.join(map(str, row)))
