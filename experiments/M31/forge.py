"""Grow a 256-letter read/write rule from two consecutive M30 states."""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import json
import sys

from board import Board, HERE, indices, mix, sample
PREV = HERE.parent/'M30'
sys.path.insert(0, str(PREV))
from grow import Dial, INDEX, eliminate, make_shift, parity, reduce_word, ring, save
from plane import observer, raw, worlds
from run import axes, orbit

k = Dial(json.loads((PREV/'dial.json').read_text()))
past = json.loads((PREV/'run.json').read_text())
half = int(past['half'], 16)
step = [k.sweep(e) for e in axes]


def line(p):
    row = observer(p)
    return sample(row, [make_shift(v) for v in k.back])


def bias(p, seat=0):
    return parity(observer(p) & (ring[seat] ^ k.translate(0)))


def later(row):
    return sample(row, step)


def capture(x, primes, seats=(0, 0)):
    # Direct M25 world reads, independent of the compiled endpoint masks.
    masks = []
    for y, seat in zip((x, k.sweep(x)), seats):
        for z in (y, y ^ half):
            bits = worlds(ring[seat] ^ k.translate(z))[0][1]
            masks.append(sum(((bits >> INDEX[p]) & 1) << j for j, p in enumerate(primes)))
    return tuple(masks)


def bridge():
    a, b = past['complement']['bridge']
    row = line(a) ^ line(b)
    assert not bias(a) and not bias(b) and parity(half & line(a)) and parity(half & line(b))
    clock, stream = orbit(row, later)
    table, null = eliminate([sample(e, stream) for e in axes])
    assert null == [half]
    rem, x = reduce_word(table, (1 << len(stream))-1)
    assert not rem
    if parity(x & line(a)):
        x ^= half
    assert k.sweep(x) == x ^ half and k.sweep(x ^ half) == x
    assert capture(x, [a, b]) == (2, 1, 1, 2)
    return dict(pair=[a, b], clock=clock, silence=[hex(x), hex(x ^ half)])


def choose():
    primes = sorted(p for p in INDEX if raw[1] >> INDEX[p] & 1 and parity(line(p) & half))
    groups = defaultdict(list)
    for p, q in combinations(primes, 2):
        groups[p+q].append((p, q))
    n = max(groups, key=lambda v: len(groups[v]))
    return dict(total=n, pool=primes, pairs=groups[n])


def forge():
    first = bridge()
    data = choose()
    pairs = data['pairs']
    m = len(pairs)
    assert m == 29
    same = [pq for pq in combinations(data['pool'], 2) if sum(pq) == sum(first['pair'])]
    assert same == [tuple(first['pair'])]
    primes = [p for pq in pairs for p in pq]
    now = list(map(line, primes))
    lines = [now, list(map(later, now))]
    fixed = sum(bias(p) << j for j, p in enumerate(primes))

    # XOR of endpoints + 1 is the presence of a simultaneous hit on either side.
    rows = [v[2*i] ^ v[2*i+1] for v in lines for i in range(m)]
    offsets = [sum((1 ^ bias(p, j) ^ bias(q, j)) << i
                   for i, (p, q) in enumerate(pairs)) for j in range(4)]
    basis, (relation,) = eliminate(rows)
    table, null = eliminate([sample(e, rows) for e in axes])
    assert relation.bit_count() == 32 and len(null) == 3
    empty = []
    even_positions = sum(1 << (2*i) for i in range(m))
    for i in range(4):
        for j in range(4):
            rem, x = reduce_word(table, offsets[i] | (offsets[j] << m))
            if not rem:
                masks = capture(x, primes, (i, j))
                assert all(not (v & (v >> 1) & even_positions) for v in masks)
                empty.append([i, j, hex(x)])
    target = offsets[0] | (offsets[0] << m)
    assert parity(target & relation)

    # Give each possible singleton its own three readings, all at the winning time.
    visible = [sample(row, null) for v in lines for row in v[::2]]
    words, gates, guards = [], [], []
    for i in indices(relation):
        rem, x = reduce_word(table, target ^ (1 << i))
        assert not rem
        t = i//m
        dark = [j for j in range(t*m, (t+1)*m) if not relation >> j & 1]
        g, h = next((g, h) for g, h in combinations(dark, 2)
                    if len(eliminate([visible[i], visible[g], visible[h]])[0]) == 3)
        guards.append([i, g, h])
        slots = [i % m, g % m, h % m]
        fibres = {}
        for r in range(8):
            y = x ^ mix(r, null)
            state = sample(y, lines[t]) ^ fixed
            digit = sum(((state >> (2*j)) & 1) << l for l, j in enumerate(slots))
            fibres[digit] = hex(y)
        for digit in range(8):
            words.append(fibres[digit])
            side = 1 ^ (digit & 1)
            # On a dark pair exactly one endpoint is lit on this side.
            taps = [pairs[j][((digit >> l) ^ digit) & 1]
                    for l, j in enumerate(slots[1:], 1)]
            gates.append([t, side, *pairs[i % m], *taps])
    data.update(bridge=first, half=hex(half), rank=len(basis), relation=hex(relation),
                offsets=list(map(hex, offsets)), empty=empty, hidden=list(map(hex, null)),
                fixed=hex(fixed), lines=[list(map(hex, v)) for v in lines],
                guards=guards, gates=gates, words=words)
    board = Board(data)
    assert all(board.fire(board.scan(x)) == 1 << i for i, x in enumerate(board.words))
    return data


if __name__ == '__main__':
    data = forge()
    save(Path(sys.argv[1])/'board.json', data)
    print('bridge', data['bridge']['silence'], 'prime count', len(data['pool']))
    print(data['total'], len(data['pairs']), 'relation', data['relation'],
          'empty', [v[:2] for v in data['empty']], 'words', len(data['words']))
