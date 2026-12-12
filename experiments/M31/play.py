"""Re-enter the four M25 worlds, then replay using only lit prime masks."""
from pathlib import Path
import json
import struct
import sys

from board import frame, indices, load, mix
from forge import capture


def play(folder):
    board = load(folder)
    base, axes = frame(folder)
    tape = bytearray()
    for x in board.words:
        masks = capture(x, board.primes)
        assert masks == board.scan(x)
        tape.extend(struct.pack('<4Q', *masks))
    for i in range(512):
        x = base ^ mix(i, axes)
        masks = capture(x, board.primes)
        assert masks == board.scan(x)
        tape.extend(struct.pack('<4Q', *masks))
    (folder/'light.bin').write_bytes(tape)

    # Control: read the same three small endpoints for every letter on the first board.
    def fixed_tag(masks):
        return sum(((masks[0] >> (2*j)) & 1) << j for j in range(3))

    stream = struct.iter_unpack('<4Q', tape)
    fixed = {}
    for i in range(256):
        masks = next(stream)
        assert board.fire(masks) == 1 << i
        fixed[i//8, fixed_tag(masks)] = board.words[i]
    assert len(fixed) == 256
    outputs = []
    for i, masks in enumerate(stream):
        hits = board.fire(masks)
        assert hits.bit_count() & 1
        outputs.append(mix(hits, board.words))
        control = 0
        for j in indices(hits):
            control ^= fixed[j//8, fixed_tag(masks)]
        assert control == base ^ mix(i, axes)
    states = [base ^ mix(i, axes) for i in range(512)]
    lookup = {x: i for i, x in enumerate(states)}
    step = [lookup[x] for x in outputs]
    table = json.loads((folder/'frame.json').read_text())['table']
    for i, j in enumerate(step):
        a, b = i & 7, (i >> 3) & 7
        assert j == i ^ (table[a][b] << 6)
        assert step[j] == i
    assert all(len(set(line)) == 8 for grid in (table, list(zip(*table))) for line in grid[1:])
    print('physical', len(tape)//32, 'control fixed', len(outputs),
          'fixed', sum(i == j for i, j in enumerate(step)),
          'two-cycles', sum(i < j for i, j in enumerate(step)))

    # Pass the new third register to the second input of the next rewrite.
    seen, rings = set(), []
    for start in range(len(step)):
        if start in seen:
            continue
        ring, i = [], start
        while i not in seen:
            ring.append(i)
            seen.add(i)
            j = step[i]
            i = (j >> 3) | ((j & 7) << 6)
        assert i == start
        rings.append(ring)
    rings.sort(key=len, reverse=True)
    (folder/'wheel.json').write_text(json.dumps(rings, separators=(',', ':'))+'\n')
    print('rings', list(map(len, rings)))


if __name__ == '__main__':
    play(Path(sys.argv[1]))
