"""Replace the elapsed tick with overlap of two consecutive three-bit readings."""
from pathlib import Path
import json
import struct
import sys

from loom import HERE, cycles
PREV = HERE.parent/'M31'
sys.path.insert(0, str(PREV))
from board import frame, load, mix
from forge import INDEX, k, ring, save, worlds


def read(row, ports):
    return sum(((row >> i) & 1) << j for j, i in enumerate(ports))


def physical():
    board = load()
    data = json.loads((PREV/'board.json').read_text())
    borrowed = sorted({(t, board.primes.index(p)//2) for t, _, _, _, g, h in data['gates']
                       for p in (g, h)})
    taps = [[j for t, j in borrowed if t == i] for i in range(2)]
    assert len(taps[0]) == len(taps[1]) == 3 and taps[0][0] == taps[1][0]
    pairs = data['pairs']
    ports = [[pairs[j][0] for j in ids] for ids in taps]
    # At the third and fourth readings turn the first borrowed pair over.
    partner = pairs[taps[0][0]][1]
    ports += [[partner, *p[1:]] for p in ports[:2]]
    tape = list(struct.iter_unpack('<4Q', (PREV/'light.bin').read_bytes()))[256:]
    base, axes = frame()
    tags, before, codes, tails = [], [], [], []
    for i, masks in enumerate(tape):
        u, v = (read(masks[2*t], [2*j for j in ids]) for t, ids in enumerate(taps))
        tag = u | (v << 3)
        tags.append(tag)
        x = k.sweep(k.sweep(base ^ mix(i, axes)))
        third, fourth = (worlds(ring[0] ^ k.translate(y))[0][1] for y in (x, k.sweep(x)))
        before.append(tag | (read(third, [INDEX[p] for p in ports[0]]) << 6))
        codes.append(tag | (read(third, [INDEX[p] for p in ports[2]]) << 6))
        tails.append(read(fourth, [INDEX[p] for p in ports[3]]))
    assert sorted(codes) == list(range(512))
    twins = {}
    for i, word in enumerate(before):
        twins.setdefault(word, []).append(i)
    assert len(twins) == 256
    diff, = {x ^ y for x, y in twins.values()}
    return ports, tags, codes, tails, diff


def join(raw, hole):
    # An exchange preserves the two overlapping symbols and the two high tail bits.
    step = raw.copy()
    patches = []
    for suffix in (hole, hole ^ 1):
        for upper in range(4):
            left, right = [
                i for i, v in enumerate(step) if (v & 63) == suffix and (v >> 7) == upper]
            if any(left in ring and right in ring for ring in cycles(step)):
                continue
            step[left], step[right] = step[right], step[left]
            patches.append([suffix, upper, left, right])
    loop, = cycles(step)
    return loop, patches


def build(folder):
    ports, tags, codes, tails, twin = physical()
    rings = json.loads((PREV/'wheel.json').read_text())
    hole, = {tags[x] for x in rings[0]} - {tags[x] for x in rings[1]}
    raw = [None]*512
    for code, end in zip(codes, tails):
        raw[code] = (code >> 3) | (end << 6)
    loop, changes = join(raw, hole)
    packed = sum((word & 7) << (3*i) for i, word in enumerate(loop))
    (folder/'time.bin').write_bytes(packed.to_bytes(192, 'little'))
    assert all(word == sum((loop[(i+j)%512] & 7) << (3*j) for j in range(3))
               for i, word in enumerate(loop))
    positions = {v: i for i, v in enumerate(loop)}
    locate = [positions[v] for v in codes]
    save(folder/'thread.json', dict(ports=ports, twin=twin, missing=hole,
                                    lengths=list(map(len, cycles(raw))),
                                    patches=changes, positions=locate, tail=tails))
    print('ports', ports, 'twins', twin, 'missing', hole)
    print('join', list(map(len, cycles(raw))), changes)


if __name__ == '__main__':
    build(Path(sys.argv[1]))
