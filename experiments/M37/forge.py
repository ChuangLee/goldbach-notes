"""A prefix jump adds a forbidden sum. Compile the resulting graph into columns."""
from collections import Counter, defaultdict
from itertools import combinations
from random import Random
from struct import pack, unpack_from


def graph(ps, targets):
    edges = {}
    for p in sorted(ps):
        adj = [t-p for t in targets if t-p != p and t-p in ps]
        if adj:
            edges[p] = adj
    return edges


def jump(ps, a, b):
    # Alternating signs on a two-colour path put the same sign at x,y.
    # Pick the first +1 that closes a triangle with an external neighbour.
    jumps = []
    for p, adj in graph(ps, [a, b]).items():
        if len(adj) != 2:
            continue
        x, y = adj
        m = x + y
        if m//2 in ps or not a//2 < m < 3*a//2:
            continue
        nodes = [x, y, p]
        tails = [(q, t-q) for q in nodes for t in (a, b, m)
                 if t-q in ps and t-q not in nodes]
        if tails:
            jumps.append((x, y, p, tails))
    x, y, p, tails = min(jumps)
    return [a, b, x+y], dict(x=x, y=y, shared=p, tails=tails)


def solve(adj, fold):
    # At a degree-three site the three incident characters multiply to +1.
    # Eliminate the largest edge in each relation. The sign at the larger
    # endpoint of every edge differs from that at the smaller endpoint.
    edges = [(p, q) for p in adj for q in sorted(adj[p]) if p < q]
    index = {edge: i for i, edge in enumerate(edges)}

    def ix(p, q):
        return index[min(p, q), max(p, q)]

    pivots = {}
    for p, neighbours in adj.items():
        if not fold or len(neighbours) != 3:
            continue
        row = sum(1 << ix(p, q) for q in neighbours)
        parity = sum(p > q for q in neighbours) % 2
        while row and (i := row.bit_length()-1) in pivots:
            r, s = pivots[i]
            row ^= r
            parity ^= s
        if row:
            pivots[i] = row ^ (1 << i), parity
        else:
            assert not parity

    labels = {}
    for i in range(len(edges)):
        if i not in pivots:
            labels[i] = 1 << i, 0
            continue
        row, parity = pivots[i]
        word = 0
        while row:
            j = row.bit_length()-1
            w, s = labels[j]
            word ^= w
            parity ^= s
            row ^= 1 << j
        labels[i] = word, parity

    columns = {}
    for p, neighbours in adj.items():
        factors = []
        for q in neighbours:
            word, sign = labels[ix(p, q)]
            factors.append((word, sign ^ (p > q)))
        if fold and len(factors) == 3:
            factors.pop()  # Already the product of the two remaining factors.
        expansion = [(0, 0)]
        for w, s in factors:
            expansion += [(w ^ u, s ^ t) for u, t in expansion]
        columns[p] = expansion[1:]
    return columns


def project(columns, bits=12, seed=37):
    # A random linear map, injective only on the letters that actually occur.
    rng = Random(seed)
    levels = defaultdict(set)
    for terms in columns.values():
        for word, _ in terms:
            levels[word.bit_length()-1].add(word)
    used = {0}
    encoding = {}
    for i, words in sorted(levels.items()):
        offsets = {}
        for word in sorted(words):
            t = word ^ (1 << i)
            offset = 0
            while t:
                j = t.bit_length()-1
                offset ^= encoding[1 << j]
                t ^= 1 << j
            offsets[word] = offset
        assert len(set(offsets.values())) == len(words)
        for _ in range(5000):
            high = rng.getrandbits(bits)
            if all(high ^ v not in used for v in offsets.values()):
                break
        else:
            raise ValueError('No fresh image for this set of letters')
        for word, offset in offsets.items():
            encoding[word] = high ^ offset
            used.add(encoding[word])
    return {p: [(-1 if s else 1)*encoding[w] for w, s in terms]
            for p, terms in columns.items()}


def write(path, words):
    data = bytearray()
    for p, terms in words.items():
        data.extend(pack('<IB', p, len(terms)))
        data.extend(pack(f'<{len(terms)}h', *terms))
    path.write_bytes(data)


def read(path):
    data = path.read_bytes()
    pos, words = 0, {}
    while pos < len(data):
        p, n = unpack_from('<IB', data, pos)
        words[p] = unpack_from(f'<{n}h', data, pos+5)
        pos += 5 + 2*n
    return words


def weight(terms, row):
    return 1 + sum((-1 if t < 0 else 1) * (-1)**((abs(t) & row).bit_count())
                   for t in terms)


def check(words, targets, bits=12):
    # Directly intersect occupied row sets, independently of the XOR listener.
    count = 1 << bits
    full = (1 << count)-1
    digit = [full // ((1 << (1 << i)) + 1) for i in range(bits)]
    masks = {}
    for p, terms in words.items():
        mask = full
        for term in terms:
            positive = full if term > 0 else 0
            for i, d in enumerate(digit):
                if abs(term) & (1 << i):
                    positive ^= full ^ d
            mask &= positive
        height = len(terms)+1
        assert mask.bit_count()*height == count
        masks[p] = mask, height
    deleted = Counter()
    for (p, (a, u)), (q, (b, v)) in combinations(masks.items(), 2):
        total = u*v*(a & b).bit_count()
        if p+q in targets:
            assert total == 0
            deleted[p+q] += 1
        else:
            assert total == count
    return [deleted[t] for t in targets]
