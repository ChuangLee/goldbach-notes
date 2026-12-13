"""Replay a word on two tapes without a sieve, class labels or a target oracle."""
from pathlib import Path
import json
import sys

from motion import Port, execute

HERE = Path(__file__).resolve().parent


def pack(row):
    return bytes(a | b << 2 | c << 4 | d << 6
                 for a, b, c, d in zip(*(row[k::4] for k in range(4))))


def unpack(data):
    return bytes((x >> shift) & 3 for x in data for shift in (0, 2, 4, 6))


def play(row, strides, word):
    port = Port(row, strides)
    result = dict(hits=port.hits(word).bit_count())
    if result['hits']:
        start = next(port.starts(word))
        trace = execute(row, strides, word, start)
        a, b = (x['count'] for x in trace['runs'])
        assert a[0] == b[0] and abs(a[1]-b[1]) == 1
        result.update(trace)
    return result


def transpose(row, steps, first, second):
    # The two itineraries disagree at a single intermediate column.
    port = Port(row, steps)
    start, = port.starts(second)
    a = b = start
    different = []
    for u, v in zip(first, second):
        a += steps[u]
        b += steps[v]
        if a != b:
            different.append((b, a))
    (src, dst), = different
    assert a == b and row[src] == 1 and row[dst] == 0
    moved = bytearray(row)
    moved[src], moved[dst] = moved[dst], moved[src]
    return bytes(moved), [2*src+1, 2*dst+1]


if __name__ == '__main__':
    book = json.loads((HERE/'orders.json').read_text())
    data = (HERE/'duet.bin').read_bytes()
    assert len(data) == book['N']//8
    half = len(data)//2
    rows = [unpack(data[:half]), unpack(data[half:])]
    moved, change = transpose(rows[0], book['strides'],
                              *(tuple(map(int, w)) for w in book['words']))
    assert change == book['transpose']
    rows.append(moved)
    words = sys.argv[1:] or book['words']
    for raw in words:
        if len(raw) < 2 or set(raw)-set('01'):
            raise SystemExit('use a word with at least two binary symbols')
        word = tuple(map(int, raw))
        for name, row in zip(('P', 'F', 'P*'), rows):
            print(raw, name, json.dumps(play(row, book['strides'], word)))
