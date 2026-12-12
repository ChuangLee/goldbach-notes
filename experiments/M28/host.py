"""Standalone machine. Input bit j is the status of primes[j] in graft.json."""
from pathlib import Path
import json
import sys


def hear(state, masks):
    return sum(((state & m).bit_count() & 1) << j for j, m in enumerate(masks))


class Host:
    def __init__(self, data):
        self.shift = [int(x, 16) for x in data['shift']]
        self.watch = [int(x, 16) for x in data['watch']]
        self.output = data['output']
        self.low, self.gate, self.pulse, self.insert = [
            int(data[k], 16) for k in ('low', 'gate', 'pulse', 'insert')]

    def step(self, v, bank):
        shifted = hear(v, self.shift)
        low = (v & self.low).bit_count() & 1

        def try_gate(key, mode):
            bit = (v & key).bit_count() & 1
            add = self.output[4*mode + 2*low + bit]
            return shifted ^ (self.insert if add else 0)

        trial = try_gate(self.gate, bank)
        if not hear(v ^ trial, self.watch):
            bank ^= 1
            trial = try_gate(self.gate ^ self.pulse, bank)
        return trial, bank


if __name__ == '__main__':
    machine = Host(json.loads(Path(__file__).with_name('graft.json').read_text()))
    v, mode, turns = [int(a, 0) for a in sys.argv[1:]]
    for _ in range(turns):
        v, mode = machine.step(v, mode)
    print(hex(v), mode)
