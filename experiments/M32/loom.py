"""Two permutations as instructions. All states receive the same sequence of ticks."""
import json
from math import gcd, lcm
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent


def cycles(p):
    if sorted(p) != list(range(len(p))):
        raise ValueError("expected a permutation")
    seen, rings = set(), []
    for start in range(len(p)):
        if start in seen:
            continue
        ring = []
        x = start
        while x not in seen:
            ring.append(x)
            seen.add(x)
            x = p[x]
        rings.append(ring)
    return sorted(rings, key=len, reverse=True)


def power(p, t):
    out = [None]*len(p)
    for ring in cycles(p):
        for i, x in enumerate(ring):
            out[x] = ring[(i+t) % len(ring)]
    return out


def pulse(w, a, b):
    # W first, then b ordinary positions along the new circular tape.
    return [(y+b) % len(w) for y in power(w, a)]


def resonance(w):
    # Try short signed periods until the only even orbit is a usable pair.
    n = len(w)
    for cost in range(2, n):
        for b in range(1, cost, 2):
            for a in (cost-b, b-cost):
                rings = cycles(pulse(w, a, b))
                even = [r for r in rings if len(r) % 2 == 0]
                if len(even) != 1 or len(even[0]) != 2:
                    continue
                x, y = even[0]
                if gcd(y-x, n) == 1:
                    sizes = list(map(len, rings))
                    return dict(W=a, T=b, repeat=lcm(*(m for m in sizes if m % 2)),
                                lengths=sizes, pair=[x, y])
    raise ValueError("no pulse")


def shared(left, right):
    # Two W ticks, so changing one successor pair does not change parity.
    n = len(left)
    for b in range(1, n, 2):
        layouts = [cycles(pulse(w, 2, b)) for w in (left, right)]
        even = [[r for r in rs if len(r) % 2 == 0] for rs in layouts]
        if even[0] != even[1] or len(even[0]) != 1 or len(even[0][0]) != 2:
            continue
        x, y = even[0][0]
        if gcd(y-x, n) != 1:
            continue
        sizes = [list(map(len, rs)) for rs in layouts]
        t = lcm(*(k for row in sizes for k in row if k % 2))
        return dict(W=2, T=b, repeat=t, lengths=sizes, pair=[x, y])
    raise ValueError("no shared pulse")


class Clock:
    def __init__(self, data):
        self.w = data['W']
        self.n = len(self.w)
        beat = data['beat']
        self.pair = beat['pair']
        self.stride = self.pair[1]-self.pair[0]
        self.hit = power(pulse(self.w, beat['W'], beat['T']), beat['repeat'])
        assert [i for i, x in enumerate(self.hit) if x != i] == self.pair

    def route(self, a, b):
        # Return the left endpoints of the successive edges of a path, then backtrack.
        if not 0 <= a < self.n or not 0 <= b < self.n:
            raise ValueError("position outside tape")
        hops = (b-a)*pow(self.stride, -1, self.n) % self.n
        if hops > self.n//2:
            a, hops = b, self.n-hops
        path = [(a+i*self.stride) % self.n for i in range(hops)]
        return path + path[-2::-1]

    def swaps(self, pairs):
        # Adjacent rotations combine. One resonance sits BETWEEN each two numbers.
        program = [0]
        for a, b in pairs:
            for x in self.route(a, b):
                offset = x-self.pair[0]
                program[-1] = (program[-1]-offset) % self.n
                program.append(offset % self.n)
        return program

    def compile(self, target):
        if len(target) != self.n:
            raise ValueError("wrong tape length")
        return self.swaps((ring[0], b) for ring in cycles(target) for b in ring[1:])

    def run(self, x, program):
        x = (x+program[0]) % self.n
        for shift in program[1:]:
            x = (self.hit[x]+shift) % self.n
        return x

    def replace(self, program):
        # Interpret the same word under the current W, then adopt the new map.
        return [self.w[self.run(x, program)] for x in range(self.n)]

    def evaluate(self, program):
        # Track which input currently occupies each site in the rotating frame.
        order = list(range(self.n))
        shift = program[0]
        for t in program[1:]:
            i, j = [(x-shift) % self.n for x in self.pair]
            order[i], order[j] = order[j], order[i]
            shift += t
        out = [None]*self.n
        for i, original in enumerate(order):
            out[original] = (i+shift) % self.n
        return out


if __name__ == '__main__':
    data = json.loads((HERE/'clock.json').read_text())
    clock = Clock(data)
    if len(sys.argv) == 1:
        for i in range(3):
            print(i, list(map(len, cycles(clock.w))))
            if i < 2:
                clock = Clock(dict(W=clock.replace(data['program']), beat=data['beat']))
        assert clock.w == data['W']
    else:
        a, b = map(int, sys.argv[1:])
        tape = clock.swaps([(a, b)])
        print(json.dumps(tape, separators=(',', ':')))
        print('hits', len(tape)-1, 'images', clock.run(a, tape), clock.run(b, tape))
