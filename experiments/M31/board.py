"""Evaluator. The inputs to fire are four masks of lit prime positions."""
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent


def indices(bits):
    while bits:
        bit = bits & -bits
        yield bit.bit_length()-1
        bits ^= bit


def mix(bits, values):
    if bits < 0 or bits.bit_length() > len(values):
        raise ValueError("word too wide")
    result = 0
    for i in indices(bits):
        result ^= values[i]
    return result


def sample(x, rows):
    return sum(((x & r).bit_count() & 1) << j for j, r in enumerate(rows))


class Board:
    def __init__(self, data):
        self.words = [int(x, 16) for x in data['words']]
        self.hidden = [int(x, 16) for x in data['hidden']]
        self.primes = [p for pq in data['pairs'] for p in pq]
        self.ones = (1 << len(self.primes))-1
        self.lines = [[int(v, 16) for v in line] for line in data['lines']]
        self.fixed = int(data['fixed'], 16)
        self.gates = []
        for t, side, *ports in data['gates']:
            need = sum(1 << self.primes.index(p) for p in ports)
            assert need.bit_count() == 4
            self.gates.append((2*t+side, need))

    def scan(self, x):
        # Time 0, time 0 + half a period, time 1, time 1 + half a period.
        a, b = (sample(x, line) ^ self.fixed for line in self.lines)
        return a, a ^ self.ones, b, b ^ self.ones

    def fire(self, masks):
        return sum(1 << i for i, (j, need) in enumerate(self.gates)
                   if masks[j] & need == need)

    def rewrite(self, x):
        return mix(self.fire(self.scan(x)), self.words)


def load(path=HERE):
    return Board(json.loads((path/'board.json').read_text()))


def frame(path=HERE):
    data = json.loads((path/'frame.json').read_text())
    return int(data['zero'], 16), [int(z, 16) for z in data['axes']]


if __name__ == '__main__':
    board = load()
    a, b, c = map(int, sys.argv[1:])
    if not all(0 <= v < 8 for v in (a, b, c)):
        raise ValueError('three digits from 0 to 7 expected')
    zero, axes = frame()
    x = zero ^ mix(a | (b << 3) | (c << 6), axes)
    calls = board.fire(board.scan(x))
    y = mix(calls, board.words)
    hidden = [mix(i, board.hidden) for i in range(8)]
    print(hex(x), list(indices(calls)), hex(y), (a, b, c ^ hidden.index(x ^ y)))
