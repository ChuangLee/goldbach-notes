"""Listen to crossed factors. No primality table or ancestral transition file needed."""
from pathlib import Path
from struct import pack, unpack_from
import sys

HERE = Path(__file__).resolve().parent
H = 16384
N = 2*H
A, B = N-5, N-4


def shift(x, d):
    return x//H*H + (x+d) % H


def inverse(m):
    return {y: x for x, y in m.items()}


def chain(*maps):
    """Sparse permutations in execution order."""
    out = {}
    for start in set().union(*maps):
        x = start
        for m in maps:
            x = m.get(x, x)
        if start != x:
            out[start] = x
    return out


def translate(m, d):
    return {shift(x, d): shift(y, d) for x, y in m.items()}


def contact(u, v):
    return chain(u, v, inverse(u), inverse(v))


def walk(size):
    # Compiled form of the illuminated triple train in build.py.
    rail = list(range(N))
    for i in range(size):
        rail[shift(A-1, i)] = shift(A-1, (i+2) % size)
    return rail


def tick(rail, echo):
    return [rail[echo.get(x, x)] for x in range(N)]


def lap(step, start=A):
    x, word = start, []
    while not word or x != start:
        if len(word) == len(step):
            raise ValueError('open trajectory')
        word.append(x//H)
        x = step[x]
    return word


def decode(word):
    """Assign a silent beat to the light just preceding it."""
    pulses, on = [], 0
    for bit in word:
        if bit:
            on += 1
        else:
            pulses.append(2*on-1)
    return 2*on, pulses


def waves(tracks):
    out = bytearray()
    for track in tracks:
        v = sum(bit << i for i, bit in enumerate(track))
        out += pack('<H', len(track)) + v.to_bytes((len(track)+7)//8, 'little')
    return out


def listen(raw):
    data, cursor = [], 0
    while cursor < len(raw):
        length, = unpack_from('<H', raw, cursor)
        cursor += 2
        end = cursor+(length+7)//8
        if end > len(raw):
            raise ValueError('short track')
        v = int.from_bytes(raw[cursor:end], 'little')
        data.append([(v >> i) & 1 for i in range(length)])
        cursor = end
    return data


def load_banks(raw):
    records, cursor = [], 0
    while cursor < len(raw):
        count, = unpack_from('<H', raw, cursor)
        cursor += 2
        edges = {}
        for _ in range(count):
            a, b, c = unpack_from('<3H', raw, cursor)
            cursor += 6
            edges.update({a: b, b: c, c: a})
        assert len(edges) == 3*count
        records.append(edges)
    assert len(records) == 18
    return list(zip(records[::2], records[1::2]))


def cross(raw):
    banks = load_banks(raw)
    rail = walk(H)
    for u, v in banks:
        assert tick(rail, contact(u, v)) == rail
    return waves(lap(tick(rail, contact(banks[0][0], v))) for _, v in banks[1:])


def tune(raw, target):
    """Combine the two reference banks before playing the requested length."""
    if target % 2 or not 6 <= target <= H:
        raise ValueError('even target from 6 through 16384 expected')
    first, second = load_banks(raw)[:2]
    u, v = (a | b for a, b in zip(first, second))
    action = contact(u, translate(v, target))
    return lap(tick(walk(target), action))


def unpack_message(raw):
    tracks = list(map(decode, listen(raw)))
    grid = tracks[0][1]
    ink = [set(p) for _, p in tracks[1:]]
    assert len(ink) == 7 and len(grid) == 151
    assert all(v <= set(grid) for v in ink)
    bits = [int(p in channel) for p in grid for channel in ink]
    assert sum(bits) % 2 == 0
    data = sum(bit << i for i, bit in enumerate(bits[:-1])).to_bytes(132, 'little')
    small = list(data[:4])
    return [1024-sum(small), *small], data[4:]


if __name__ == '__main__':
    actors = (HERE/'actors.bin').read_bytes()
    if len(sys.argv) == 1:
        raw = cross(actors)
        layout, tape = unpack_message(raw)
        print('periods', list(map(len, listen(raw))))
        print('rings', layout, 'payload', len(tape), 'bytes')
    else:
        word = tune(actors, int(sys.argv[1]))
        total, starts = decode(word)
        print('period', len(word), 'sum', total, 'ordered', len(starts))
        print('pairs', [(p, total-p) for p in starts if p <= total-p])
