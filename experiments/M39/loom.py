"""Make two banks of disjoint flips on one binary support."""
from collections import defaultdict
from itertools import combinations
from math import isqrt
from random import Random
from struct import pack, unpack_from

OFFSETS = sorted(sum(c) for c in combinations([2**i for i in range(1, 8)], 5))
EDGE = max(OFFSETS)


def primes(n):
    p = bytearray([1])*n
    p[:2] = bytes(2)
    for i in range(2, isqrt(n)+1):
        if p[i]:
            p[i*i::i] = bytes(len(p[i*i::i]))
    p[2] = 0
    return p


def signature(side, i, step=1):
    return sum(side[i+step*d] << k for k, d in enumerate(OFFSETS))


def weave(n=1 << 18):
    prime = primes(n)
    while any(prime[i] and prime[n-i] for i in range(n//2-EDGE+1, n//2, 2)):
        n -= 4
    left = prime[:n]
    right = bytearray([0])+left[:0:-1]
    limit = n//2-EDGE
    low = range(3, limit, 2)
    interior = range(EDGE+3, limit, 2)
    joint = [i for i in low if left[i] and right[i]]
    sources = [i for i in interior if right[i] and not left[i]
               and not any(left[i-d] and right[i-d] for d in OFFSETS)]
    blocked = {x+d for x in joint for d in OFFSETS}
    empty = [i for i in interior if not left[i] and not right[i] and i not in blocked]
    rng = Random(39)
    rng.shuffle(sources)
    rng.shuffle(empty)

    # An existing 11 column x, a 01 column z and a 00 column v.
    # Right moves z -> v, left moves x -> z. Keep off-centre changes apart.
    ends, options = defaultdict(list), defaultdict(list)
    for v in empty:
        ends[signature(left, v, -1)].append(v)
    for z in sources:
        t = signature(left, z, -1)
        if t in ends:
            options[signature(right, z)].append((z, t))

    banned = set()

    def take(code):
        bucket = options[code]
        while bucket:
            z, t = bucket.pop()
            if z in banned:
                continue
            pool = ends[t]
            while pool and (pool[-1] in blocked or pool[-1]-z in OFFSETS):
                pool.pop()
            if not pool:
                continue
            v = pool.pop()
            for d in OFFSETS:
                banned.update((z-d, z+d, v-d))
                blocked.add(z+d)
            return z, v

    picks, later = {}, []
    for x in sorted(joint, key=lambda i: len(options.get(signature(right, i), ()))):
        choice = take(signature(right, x))
        if choice:
            picks[x] = choice
        else:
            later.append(x)
    for x in later:
        code = signature(right, x)
        for k in sorted((k for k in options if options[k]),
                        key=lambda k: ((k ^ code).bit_count(), -len(options[k]))):
            choice = take(k)
            if choice:
                picks[x] = choice
                break
        else:
            raise ValueError('out of spare columns')

    # Give each residual bit its own two-site correction in a quiet column.
    moved = {p for pair in picks.values() for p in pair}
    excluded = {p-d for p in moved for d in OFFSETS} | moved
    spare = [i for i in low if not right[i] and i not in excluded]
    rng.shuffle(spare)
    bins = [defaultdict(list), defaultdict(list)]
    for i in spare:
        bins[left[i]][signature(right, i)].append(i)

    def patch(bit, excess):
        a, b = bins if excess else bins[::-1]
        for k, row in a.items():
            if row and not k & bit and b.get(k | bit):
                return row.pop(), b[k | bit].pop()
        raise ValueError('no correction for bit '+str(bit))

    pairs = []
    for x, (z, v) in picks.items():
        new = signature(right, z)
        mask = signature(right, x) ^ new
        word = [x, z]
        while mask:
            bit = mask & -mask
            mask ^= bit
            word.extend(patch(bit, new & bit))
        pairs.append((word, [n-z, n-v]))
    return n, left, pairs


def dump(path, n, words):
    out = bytearray(pack('<IH', n, len(words)))
    for w in words:
        out.extend(pack(f'<B{len(w)}I', len(w), *w))
    path.write_bytes(out)


def load(path):
    data = path.read_bytes()
    n, size = unpack_from('<IH', data)
    words, offset = [], 6
    for _ in range(size):
        k = data[offset]
        words.append(unpack_from(f'<{k}I', data, offset+1))
        offset += 1+4*k
    return n, words
