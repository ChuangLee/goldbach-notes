"""Bus 131. Move one contact across the rough triples of a transported world."""
import json
from math import isqrt, log
from pathlib import Path
import sys

from ear import A, H, HERE, contact, shift, tick, walk
from build import first, letters, place
from returning import grow


WORLD = 'cheap_65536_0.1_OL4-MLB-WZ3.json'


def sieve(limit):
    valid = bytearray(b'\1') * (limit+1)
    valid[:2] = b'\0\0'
    for k in range(2, isqrt(limit)+1):
        if valid[k]:
            valid[k*k::k] = bytes((limit-k*k)//k+1)
    return [i for i, flag in enumerate(valid) if flag]


def prime(p, primes):
    for d in primes:
        if d*d > p:
            break
        if p % d == 0:
            return False
    return p > 1


def probe(n, primes, program, u, v):
    q = next(t for t in primes if t**4 > n)
    # Choose the addresses from N, before consulting any world.
    tests = dict(double=lambda r, p: r > 2*q,
                 total=lambda r, p: r**3 > n,
                 rest=lambda r, p: r**3 > p)
    pins, allowed = {}, []
    for r in primes:
        if r < q:
            continue
        p = n-q*q*r
        if p < 3 or r >= H:
            break
        if prime(p, primes):
            allowed.append(r)
            for key, passes in tests.items():
                if key not in pins and passes(r, p):
                    pins[key] = r
            if len(pins) == len(tests):
                break
    assert pins.keys() == tests.keys()

    def cell(r):
        return ','.join(str(int(program['G']*log(t)/log(n))) for t in (q, q, r))

    def weight(r):
        return program['w'].get(cell(r), 1.0)

    # Extend through a positive control if the initial segment is all zero.
    if not any(map(weight, allowed)):
        for r in primes:
            if r <= allowed[-1]:
                continue
            p = n-q*q*r
            if p < 3 or r >= H:
                break
            if prime(p, primes):
                allowed.append(r)
                if weight(r):
                    break
    live = [r for r in allowed if weight(r) > 0]
    left = place(u, allowed)
    rail = walk(H)

    def read(support, r):
        step = tick(rail, contact(left, place(v, support)))
        return step[shift(A, r-1)] // H

    cells = {}
    for name in tests:
        r = pins[name]
        cells[name] = [r, n-q*q*r, cell(r), read(allowed, r), read(live, r)]
    r = pins['rest']
    other = live[0]
    assert cell(r) in program['w'] and weight(r) == 0 and cell(other) in program['w']
    # Swap two weights on the same S4, Omega=3 layer. Preserve its entire histogram.
    swap = [t for t in live if t != other] + [r]
    assert [read(live, t) for t in (r, other)] == [1, 0]
    assert [read(swap, t) for t in (r, other)] == [0, 1]
    return dict(N=n, q=q, pins=cells, control=[other, cell(other), weight(other)],
                swap=[read(swap, r), read(swap, other)])


if __name__ == '__main__':
    folder = Path(sys.argv[1])
    program = json.loads((HERE.parents[1]/'x/rev/pred/worlds'/WORLD).read_text())
    g, *_ = grow((folder/'sound.bin').read_bytes())
    j, _, _, _, c = first(g)
    u, v = letters(j, c)
    primes = sieve(1 << 20)
    rows = [probe(1 << k, primes, program, u, v) for k in range(16, 41, 2)]
    result = dict(world=WORLD, fields=['r', 'p', 'cell', 'real', 'world'], rows=rows)
    (folder/'target.json').write_text(json.dumps(result, separators=(',', ':'))+'\n')
    for row in rows:
        print(row['N'], row['q'], row['pins']['rest'],
              'double/total/rest', ''.join(str(z[-1]) for z in row['pins'].values()))
