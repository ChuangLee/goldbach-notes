"""Forget vertex names after gluing products. No external packages."""
import math
from itertools import combinations
from random import Random


def sieve(n):
    p = bytearray(b'\x01') * (n + 1)
    p[0:2] = b'\x00\x00'
    for i in range(2, math.isqrt(n) + 1):
        if p[i]:
            p[i*i::i] = bytes((n - i*i)//i + 1)
    return p


def liouville(m, prime):
    values = [1] * (m + 1)
    for p in range(2, m + 1):
        if not prime[p]:
            continue
        d = p
        while d <= m:
            for k in range(d, m + 1, d):
                values[k] *= -1
            d *= p
    return values


def bits(n):
    while n:
        bit = n & -n
        yield bit.bit_length() - 1
        n ^= bit


def read(adj):
    """Input is the anonymous graph, one bitset per vertex."""
    edges = sum(row.bit_count() for row in adj)//2
    triangles = sum((adj[i] & adj[j]).bit_count()
                    for i, row in enumerate(adj) for j in bits(row)
                    if i < j)//3
    colors, parts, bip = {}, [], True
    for i in range(len(adj)):
        if i in colors:
            continue
        queue = [i]
        colors[i] = 0
        for v in queue:
            for w in bits(adj[v]):
                if w not in colors:
                    colors[w] = 1 - colors[v]
                    queue.append(w)
                elif colors[w] == colors[v]:
                    bip = False
        parts.append(len(queue))
    return dict(edges=edges, triangles=triangles, bipartite=bip,
                components=sorted(parts, reverse=True))


def experiment(n, prime):
    r = math.isqrt(n - 1)
    lam = liouville(r, prime)
    vertices = [i for i in range(math.isqrt(n//4) + 1, r + 1)
                if math.gcd(i, n) == 1]
    # Independent relabellings keep incidences within one world.
    names = ['prime', 'prime_even', 'prime_odd']
    order = [list(range(len(vertices))) for _ in names]
    for s, lab in enumerate(order):
        Random(n + s).shuffle(lab)
    graphs = [[0] * len(vertices) for _ in names]
    # For the X17 comparison u(t), strip its common positive scalar.
    y = int(math.exp(math.log(n)**(1/3)))
    wheel = math.prod(i for i in range(2, y + 1) if prime[i])
    mask = [0] * len(vertices)
    plus = [0] * len(vertices)
    for i, j in combinations(range(len(vertices)), 2):
        a, b = vertices[i], vertices[j]
        t = a*b
        if math.gcd(n-t, wheel) == 1:
            mask[i] |= 1 << j
            mask[j] |= 1 << i
            if lam[a] == lam[b]:
                plus[i] |= 1 << j
                plus[j] |= 1 << i
        if not prime[n-t]:
            continue
        for s in (0, 1 if lam[a] == lam[b] else 2):
            u, v = order[s][i], order[s][j]
            graphs[s][u] |= 1 << v
            graphs[s][v] |= 1 << u
    # keep only edge sign bits, no lam or vertex names at read time
    def contraction(positive):
        result = 0
        for i, row in enumerate(mask):
            for j in bits(row & ((1 << i)-1)):
                kmask = row & mask[j] & ((1 << j)-1)
                disagree = kmask & (positive[i] ^ positive[j])
                result += (1 if (positive[i] >> j) & 1 else -1) * (
                    kmask.bit_count() - 2*disagree.bit_count())
        return result
    total = contraction(mask)
    signed = [contraction(plus), contraction([u ^ p for u,p in zip(mask,plus)])]
    assert signed == [total, -total]
    return dict(N=n, vertices=len(vertices), y=y,
                U_triangles=total, centered_U_signed=signed,
                graphs={key:read(adj) for key, adj in zip(names, graphs)})
