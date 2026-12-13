"""The learner sees circular binary words only. Each input bit permutes a register."""
from collections import Counter
from itertools import permutations, product
from pathlib import Path
from struct import pack, unpack_from


def dump(path, samples):
    data = bytearray()
    for a, b in samples:
        data.extend(pack('<H', len(a)))
        data.extend(bytes(a+b))
    path.write_bytes(data)


def load(path):
    data = path.read_bytes()
    pairs = []
    i = 0
    while i < len(data):
        k, = unpack_from('<H', data, i)
        i += 2
        pairs.append((data[i:i+k], data[i+k:i+2*k]))
        i += 2*k
    return pairs


def local(a, b):
    for k in range(1, len(a)+1):
        x, y = [Counter((w+w)[j:j+k] for j in range(len(w))) for w in (a, b)]
        if x != y:
            return k


def orbit(rule, tape):
    p = list(range(len(rule[0])))
    for bit in tape:
        p = [rule[bit][z] for z in p]
    remaining = set(range(len(p)))
    lengths = []
    while remaining:
        x = min(remaining)
        k = 0
        while x in remaining:
            remaining.remove(x)
            x = p[x]
            k += 1
        lengths.append(k)
    return sorted(lengths)


def sense(rule, pair):
    return [orbit(rule, tape) for tape in pair]


def learn(pairs):
    for size in range(2, 6):
        for rule in product(permutations(range(size)), repeat=2):
            if all(orbit(rule, a) != orbit(rule, b) for a, b in pairs):
                return rule
    raise ValueError('no separating register up to size five')


if __name__ == '__main__':
    import sys
    print(learn(load(Path(sys.argv[1]))))
