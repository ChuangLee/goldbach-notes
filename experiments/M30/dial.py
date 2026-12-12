"""Standalone 30-symbol machine. Only the four entry permutations and bit masks are live."""
from pathlib import Path
import json
import sys


def pack(seq):
    return sum(v << (2*i) for i, v in enumerate(seq))


def digits(word, count):
    return [(word >> (2*i)) & 3 for i in range(count)]


def mix(word, columns):
    if word < 0 or word.bit_length() > len(columns):
        raise ValueError("word outside column range")
    out = 0
    while word:
        bit = word & -word
        out ^= columns[bit.bit_length()-1]
        word ^= bit
    return out


def drop(word, j):
    shift = 2*j
    return (word & ((1 << shift)-1)) | ((word >> (shift+2)) << shift)


def make_shift(u):
    return (u << 1) | (u.bit_count() & 1)


class Dial:
    def __init__(self, data):
        self.gates = data['actions']
        self.bridge = int(data['contact'], 16)
        self.hole = data['hole']
        self.check = int(data['check'], 16)
        self.origin = int(data['origin'], 16)
        self.back = [int(v, 16) for v in data['back']]
        self.count = len(self.gates)-1
        self.high = pack([2]*self.count)

    def unpack(self, state):
        if not 0 <= state < 1 << (2*self.count):
            raise ValueError('state outside dial')
        values = digits(state, self.count)
        values.insert(self.hole, 3*((self.check & state).bit_count() & 1))
        return values

    def translate(self, state):
        return make_shift(mix(state ^ self.origin, self.back))

    def tick(self, state, direction=1, relay=True):
        values = self.unpack(state)
        outputs = [table[x][values[(j-direction) % len(values)]]
                   for j, (table, x) in enumerate(zip(self.gates, values))]
        result = drop(pack(outputs), self.hole)
        contact = (self.bridge & state).bit_count() & 1
        if relay and contact:
            result ^= self.high
        return result, contact, outputs[self.hole]

    def sweep(self, state, direction=1, relay=True):
        return self.tick(state, direction, relay)[0]

    def listen(self, state, length=60):
        # Read 4153 alone and XOR it with the discarded high bit in parallel.
        plain = fused = 0
        for i in range(length):
            state, bit, lost = self.tick(state)
            plain |= bit << i
            fused |= (bit ^ (lost >> 1)) << i
        return plain, fused


if __name__ == '__main__':
    data = json.loads(Path(__file__).with_name('dial.json').read_text())
    machine = Dial(data)
    if sys.argv[1] == 'read':
        info = json.loads(Path(__file__).with_name('run.json').read_text())
        word = mix(int(sys.argv[2], 0), [int(v, 16) for v in info['wire']['decode']])
    else:
        word = int(sys.argv[1], 0)
        for _ in range(int(sys.argv[2])):
            word = machine.sweep(word)
    print(hex(word), hex(machine.translate(word)), hex(machine.listen(word)[1]))
