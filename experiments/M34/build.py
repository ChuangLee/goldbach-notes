"""Build two prime-indexed permutations from the last M33 machine."""
from pathlib import Path
from struct import pack, unpack
import json
import sys

from ear import (A, B, H, N, HERE, chain, contact, cross, decode, inverse, lap,
                 listen, tick, translate, tune, unpack_message, walk)


def sparse(m):
    return {i: v for i, v in enumerate(m) if i != v}


def mirror(m):
    return {x ^ H: y ^ H for x, y in m.items()}


def first(g):
    assert [i for i, y in enumerate(g) if i == y] == [A, B]
    back = [0]*N
    for i, y in enumerate(g):
        back[y] = i
    j = sparse([back[y ^ H] ^ (H//2) for y in g])
    k = {g[x]: g[y] for x, y in j.items()}
    y = translate(k, A-min(k))
    z = chain(y, {g[x]: g[t] for x, t in y.items()})
    c = contact(z, translate(y, 1))
    assert len(c) == 3 and c[A-H] == A-H+1
    return j, k, y, z, c


def letters(j, c):
    # Normalize a translated copy of each local permutation at slot zero.
    j0, c0 = translate(j, -min(j)), translate(c, -min(c))
    prev = translate(j0, -1)
    u = chain(prev, translate(c0, -1), prev)
    v = chain(j0, mirror(translate(c0, 9)), j0)
    return u, v


def weave(c, size):
    # Prepend one inverse triple at a time on the light side.
    rail = list(range(N))
    rule = mirror(inverse(c))
    for i in range(size-2):
        update = {x: rail[y] for x, y in translate(rule, i-1).items()}
        for x, y in update.items():
            rail[x] = y
    assert rail == walk(size)
    return rail


def place(m, indices):
    out = {}
    for i in indices:
        chunk = translate(m, A-11+i)
        assert out.keys().isdisjoint(chunk)
        out.update(chunk)
    return out


def banks(u, v, sites):
    return place(u, sites), place(v, [-p for p in sites])


def encode(bank):
    triples = [(x, y, bank[y]) for x, y in sorted(bank.items()) if x < min(y, bank[y])]
    assert len(triples)*3 == len(bank) and all(bank[z] == x for x, y, z in triples)
    return pack('<H', len(triples)) + b''.join(pack('<3H', *r) for r in triples)


def query(s, c, left, right):
    e = contact(left, translate(right, s))
    step = tick(weave(c, s), e)
    a, b = lap(step), lap(step, B)
    assert b == a[1:] + a[:1]
    total, hits = decode(a)
    assert total == s
    diff = next((i for i, pair in enumerate(zip(a, b)) if pair[0] != pair[1]), None)
    return dict(size=s, period=len(a), first=diff, witnesses=hits,
                uncut=len(lap(tick(walk(H), e)))-H//2)


def message(layout, tape):
    data = bytes(layout[1:]) + tape
    assert len(data) == 132
    bits = [(x >> i) & 1 for x in data for i in range(8)]
    return bits + [sum(bits) & 1]


def assemble(g, primes, bits):
    j, k, y, z, c = first(g)
    u, v = letters(j, c)
    assert len(primes) == 1899
    left, right = banks(u, v, primes)
    samples = [query(s, c, left, right) for s in (H, 10000, 16382, 6)]
    pool = set(primes)
    for sample in samples:
        s = sample['size']
        assert sample['witnesses'] == [p for p in primes if s-p in pool]
        print(s, 'period', sample['period'], 'hits', len(sample['witnesses']),
              'first', sample['first'], 'uncut', sample['uncut'])

    # Use the first clock's own delays as slots. Keep one endpoint per slot.
    hits = set(samples[0]['witnesses'])
    low = sorted(p for p in hits if 2*p < H)
    high = [H-p for p in low]
    assert len(low) == 151 and hits == set(low+high)
    unused = pool-hits
    assert len(bits) == 7*len(low)
    rows = [low, high]
    for col in range(7):
        rows.append([pair[bits[7*i+col]] for i, pair in enumerate(zip(low, high))])
    actors = b''.join(encode(m) for row in rows for m in banks(u, v, sorted(unused | set(row))))
    info = dict(local=dict(J=j, K=k, Y=y, Z=z, C=c, U=u, V=v, overlap=contact(u, v)),
                primes=len(primes), slots=len(low), cases=samples)
    return actors, info


def build(folder):
    prev = HERE.parent/'M33'
    g = unpack('<32768H', (prev/'blind.bin').read_bytes())
    root = int(json.loads((HERE.parent/'M24/bits.json').read_text())[1], 16)
    primes = [3*i+1+i%2 if i else 3 for i in range(root.bit_length()) if root >> i & 1]
    lengths = json.loads((prev/'carrier.json').read_text())['lengths']
    tape = (prev/'carrier.bin').read_bytes()
    actors, info = assemble(g, primes, message(lengths, tape))
    for case in info['cases']:
        s = case['size']
        assert decode(tune(actors, s)) == (s, case['witnesses'])
    (folder/'actors.bin').write_bytes(actors)
    sound = cross(actors)
    (folder/'sound.bin').write_bytes(sound)
    layout, recovered = unpack_message(sound)
    assert recovered == tape and layout == lengths
    info.update(periods=list(map(len, listen(sound))), layout=layout)
    (folder/'delay.json').write_text(json.dumps(info, sort_keys=True, separators=(',', ':'))+'\n')
    print('crossed', info['periods'], 'layout', layout)


if __name__ == '__main__':
    build(Path(sys.argv[1]))
