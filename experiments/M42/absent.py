"""Each arrow carries the entire set of missing positions needed to execute it."""
from pathlib import Path
from struct import Struct
import sys


def chain(left, right):
    # Retain endpoints until the final observation.
    return [(x, z, a | b) for x, y, a in left for t, z, b in right if y == t]


def reverse(edges):
    return sorted((y, x, mask) for x, y, mask in edges)


def requires(edges):
    masks = sorted(set(a for _, _, a in edges))
    return [a for a in masks if not any(b != a and a & b == b for b in masks)]


def pack(variables, program):
    data = bytearray([variables, len(program)])
    arrow = Struct('<BBI')
    for edges in program:
        data.append(len(edges))
        for edge in edges:
            data.extend(arrow.pack(*edge))
    return bytes(data)


def unpack(data):
    n, k = data[:2]
    arrow = Struct('<BBI')
    i, program = 2, []
    for _ in range(k):
        size = data[i]
        i += 1
        j = i+size*arrow.size
        program.append(list(arrow.iter_unpack(data[i:j])))
        i = j
    assert i == len(data)
    return n, program


def play(data, word):
    n, program = unpack(data)
    table = dict(zip('uv', program))
    table.update({'U': reverse(table['u']), 'V': reverse(table['v'])})
    edges = table[word[0]]
    for a in word[1:]:
        edges = chain(edges, table[a])
    return requires(edges)


if __name__ == '__main__':
    data = Path(sys.argv[1]).read_bytes()
    for word in sys.argv[2:]:
        print(word, play(data, word))
