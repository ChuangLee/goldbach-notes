"""Move a rule into the low bit of a three-symbol address and back."""
from functools import lru_cache
from itertools import groupby
from math import lcm
from pathlib import Path
import json
import struct
import sys

HERE = Path(__file__).resolve().parent
PREV = HERE.parent/'M32'
sys.path.insert(0, str(PREV))
from loom import Clock, cycles, power, pulse

SIZE = 512


def pack(path, data):
    path.write_text(json.dumps(data, separators=(',', ':'))+'\n')


def words():
    tape = int.from_bytes((PREV/'time.bin').read_bytes(), 'little')
    return [((tape | tape << (3*SIZE)) >> (3*i)) & 511 for i in range(SIZE)]


def clocks():
    data = json.loads((PREV/'clock.json').read_text())
    old = Clock(data)
    return data, (tuple(old.w), tuple(old.replace(data['program'])))


def collide(rules):
    # Force a two-cycle by matching the sums of two directed edges.
    left, right = rules
    changed = [i for i in range(SIZE) if left[i] != right[i]]
    for a in range(1, SIZE):
        p = power(right, a)
        for h in changed:
            for j in range(SIZE):
                if (h-j) % 2 == 0 or h+p[h] != j+p[j]:
                    continue
                b = j-p[h]
                layouts = [cycles(pulse(w, a, b)) for w in rules]
                even = [[r for r in rings if len(r) % 2 == 0] for rings in layouts]
                if even != [[], [sorted([h, j])]]:
                    continue
                sizes = [list(map(len, rs)) for rs in layouts]
                repeat = lcm(*(n for row in sizes for n in row if n % 2))
                return dict(edges=[[h, p[h]], [j, p[j]]], total=h+p[h], W=a, T=b,
                            lengths=sizes, repeat=repeat, gap=abs(h-j))
    raise ValueError("no isolated crossing")


def train(d, spacing):
    # Walk the pulse past half the tape. Cancel the net rotation.
    v = power([(i+spacing) % SIZE for i in d], SIZE//2)
    return [(i-spacing*(SIZE//2)) % SIZE for i in v]


def source(w, beat):
    return power(pulse(w, beat['W'], beat['T']), beat['repeat'])


def emit(folder):
    data, rules = clocks()
    beat = collide(rules)
    # Put every even three-symbol word on an even site. Its mate goes one gap away.
    layout = [((x & ~1) + (x & 1)*beat['gap']) % SIZE for x in words()]
    program = Clock(data).compile(layout)
    runs = [(t, sum(1 for _ in g)) for t, g in groupby(program)]
    (folder/'align.bin').write_bytes(b''.join(struct.pack('<HH', *r) for r in runs))
    control = train(source(rules[1], beat), 1)
    sizes = list(map(len, cycles(control)))
    beat.update(hits=len(program)-1, runs=len(runs),
                spacing_one={str(i): sizes.count(i) for i in sorted(set(sizes))})
    pack(folder/'exchange.json', beat)
    print('collision', beat)


class Machine:
    def __init__(self, folder=HERE):
        self.data, self.rules = clocks()
        self.addr = words()
        self.beat = json.loads((folder/'exchange.json').read_text())
        runs = struct.iter_unpack('<HH', (folder/'align.bin').read_bytes())
        self.forward = [t for t, count in runs for _ in range(count)]
        self.backward = [-t % SIZE for t in reversed(self.forward)]

    @lru_cache(maxsize=2)
    def actions(self, w):
        # Interpret every instruction under the actual successor table.
        clock = Clock(dict(W=w, beat=self.data['beat']))
        before = clock.evaluate(self.forward)
        after = clock.evaluate(self.backward)
        d = train(source(w, self.beat), 2)
        read = [after[d[i]] for i in before]
        write = clock.evaluate(self.data['program'])
        # Run the 17-pulse prefix u times before the final W.
        updates = [tuple(w[i] for i in power(write, u)) for u in range(8)]
        return read, updates

    def exchange(self, w, x):
        read, updates = self.actions(w)
        y = read[x]
        v = updates[self.addr[y] & 7]
        return v, self.actions(v)[0][y]

    def tick(self, w, x):
        v, y = self.exchange(w, x)
        return v, (v[(y+1) % SIZE]+1) % SIZE


if __name__ == '__main__':
    if len(sys.argv) != 3:
        raise SystemExit('exchange.py build FOLDER | exchange.py POSITION CLOCK')
    if sys.argv[1] == 'build':
        emit(Path(sys.argv[2]))
    else:
        machine = Machine()
        x, rule = map(int, sys.argv[1:3])
        if not 0 <= x < SIZE or rule not in (0, 1):
            raise ValueError('position 0..511 and clock 0 or 1 expected')
        w = machine.rules[rule]
        v, y = machine.exchange(w, x)
        print(x, oct(machine.addr[x]), rule, '->', y, oct(machine.addr[y]), machine.rules.index(v))
