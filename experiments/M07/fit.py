"""Assign fixed binary addresses to a finite machine alphabet."""
from collections import Counter, defaultdict
from random import Random


def eliminate(vectors, rhs):
    rows = {}
    for x in vectors:
        y = rhs
        while x:
            k = x.bit_length()-1
            if k not in rows:
                rows[k] = (x,y)
                break
            u, v = rows[k]
            x ^= u
            y ^= v
    return rows


def solve(vectors, init):
    rows = eliminate(vectors, 1)
    # Prioritize independent pair constraints, then score actual bucket sizes.
    for k in sorted(rows):
        x, y = rows[k]
        if ((x & init).bit_count() & 1) != y:
            init ^= 1 << k
    return init


def address(row, bank):
    code = 0
    for plane in bank:
        code = (code<<1) | ((row & plane).bit_count() & 1)
    return code


def learn(rows, k, seed, attempts):
    rng = Random(seed)
    width = max(x.bit_length() for x in rows)
    ids = [0]*len(rows)
    bank, trace = [], []
    for j in range(k):
        buckets = defaultdict(list)
        for code, x in zip(ids, rows):
            buckets[code].append(x)
        cap = 1 << (k-1-j)
        best = None
        for trial in range(attempts):
            pairs = []
            for group in buckets.values():
                rng.shuffle(group)
                pairs.extend(x^y for x,y in zip(group[::2],group[1::2]))
            rng.shuffle(pairs)
            plane = solve(pairs, rng.getrandbits(width))
            cand = [c*2+((plane & x).bit_count() & 1) for c,x in zip(ids,rows)]
            sizes = Counter(cand)
            score = (sum(max(0,n-cap) for n in sizes.values()), sum(n*n for n in sizes.values()))
            if best is None or score < best[0]:
                best = score, plane, cand
            if score[0]==0:
                break
        score, plane, ids = best
        trace.append([trial+1, len(set(ids)), score[0]])
        bank.append(plane)
    return bank, trace
