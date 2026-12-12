"""A single bit at each even sum. Decoder depends only on this file and the tape."""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import json
import sys

SLOTS = range(4)
SWAP = {(1 << i) | (1 << j): tuple(i+j-k if k in (i, j) else k for k in SLOTS)
        for i, j in combinations(SLOTS, 2)}


class Incompatible(ValueError):
    pass


def positions(x):
    while x:
        k = x & -x
        yield k.bit_length()-1
        x -= k


def groups(keys):
    result = defaultdict(list)
    for a, b in combinations(sorted(keys), 2):
        result[a+b].append((a, b))
    return dict(result)


def march(pairs, size, end):
    single = sorted(s for s, contacts in pairs.items() if size < s < end and len(contacts) == 1)
    return single + [s for s in range(size+2, end, 2) if len(pairs.get(s, ())) != 1]


def moved(table, contacts, eye):
    u = eye
    for p, q in reversed(contacts):
        a = table[p]
        u = a[table[q][a[u]]]
    return int(u != eye)


def turn(eye, bit):
    return (eye+1-2*bit) % 3


def write_tape(edges, size, eye=0):
    pairs = groups(edges)
    end = size+(max(pairs)-min(pairs))//2
    assert min(pairs) < size < end < max(pairs) <= 2*size and end % 2 == 0
    table = {p: SWAP[w] for p, w in edges.items()}
    bits = sum(1 << (s//2-1) for s, v in pairs.items()
               if (s <= size or s >= end) and len(v) % 2)
    for s in march(pairs, size, end):
        b = moved(table, pairs.get(s, ()), eye)
        bits |= b << (s//2-1)
        eye = turn(eye, b)
    return bits.to_bytes(size//8, 'little')


def reflect(word, span):
    return int(format(word, f'0{span+1}b')[::-1], 2)


def peel(bits, limit):
    # Try closing a triangle on the third or fourth odd multiplicity.
    bits &= (1 << (limit+1))-1
    gen = positions(bits)
    s, t, u, v = [next(gen) for _ in range(4)]
    for order, closing in enumerate((u, v), 3):
        anchor = (s+t-closing)//2
        if anchor <= 0 or not anchor % 2:
            continue
        found = 1 << anchor
        left = bits
        while left:
            q = (left & -left).bit_length()-1-anchor
            if q > limit-anchor:
                break
            if q < found.bit_length():
                found = None
                break
            left ^= found << q
            found |= 1 << q
        if found:
            yield order, anchor, found


def recover_sums(tape):
    size = len(tape)*8
    bits = int.from_bytes(tape, 'little')
    full = sum(1 << (2*i+2) for i in positions(bits))
    first, last = (full & -full).bit_length()-1, full.bit_length()-1
    end = size+(last-first)//2
    tails = list(peel(reflect(full, 2*size), 2*size-end))
    matches, trials = [], []
    for i, a, low in peel(full, size):
        for j, b, high in tails:
            top = reflect(high, size)
            begin, stop = end-(size-b), size-a
            if not 0 <= begin <= stop:
                continue
            common = (1 << (stop+1))-(1 << begin)
            errors = ((low ^ top) & common).bit_count()
            trials.append([i, j, a, size-b, begin, stop, errors])
            if not errors:
                matches.append(low | top)
    support, = matches
    keys = list(positions(support))
    middle = {s: v for s, v in groups(keys).items() if size < s < end}
    tests, eye = {}, 0
    for t in march(middle, size, end):
        bit = (bits >> (t//2-1)) & 1
        tests[t] = eye, bit
        eye = turn(eye, bit)
    return keys, middle, tests, trials, end


def schedule(keys, pairs):
    # Each sum wakes once, at the last endpoint still missing from it.
    active = {p: set() for p in keys}
    waiting = {p: [] for p in keys}
    left = {}
    for s, group in pairs.items():
        left[s] = set()
        for pair in group:
            for p in pair:
                left[s].add(p)
                waiting[p].append(s)
    while active:
        p = max(active, key=lambda v: (len(active[v]), -v))
        yield p, sorted(active.pop(p))
        for s in waiting[p]:
            left[s].remove(p)
            if len(left[s]) == 1:
                active[next(iter(left[s]))].add(s)


def recover(tape):
    keys, pairs, tests, trials, end = recover_sums(tape)
    states, trace = [{}], []
    for p, sums in schedule(keys, pairs):
        candidates = []
        for table in states:
            for edge in SWAP.values():
                table[p] = edge
                for s in sums:
                    eye, answer = tests[s]
                    if moved(table, pairs[s], eye) != answer:
                        break
                else:
                    candidates.append(table.copy())
        states = candidates
        trace.append([p, len(sums), len(states)])
        if not states:
            raise Incompatible(p)
    table, = states
    code = {edge: w for w, edge in SWAP.items()}
    edges = [[p, code[table[p]]] for p in keys]
    assert write_tape(dict(edges), len(tape)*8) == tape
    return dict(size=len(tape)*8, end=end, trials=trials, groups=len(pairs),
                solo=sum(len(a) == 1 for a in pairs.values()), edges=edges, trace=trace)


if __name__ == '__main__':
    recovered = recover(Path(sys.argv[1]).read_bytes())
    Path(sys.argv[2]).write_text(json.dumps(recovered, separators=(',', ':'))+'\n')
    print('recovered', len(recovered['edges']), 'peak', max(s[-1] for s in recovered['trace']))
