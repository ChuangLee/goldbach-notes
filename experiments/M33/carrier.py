"""Run both physical clocks. Record only the light at prime 4217 after exchange."""
from pathlib import Path
import json
import sys

from exchange import Machine, PREV, pack, source, train
from loom import Clock, cycles
sys.path.insert(0, str(PREV.parent/'M31'))
from board import frame, mix
from forge import INDEX, k, ring, worlds


def physical():
    positions = json.loads((PREV/'thread.json').read_text())['positions']
    base, axes = frame()
    bits = [None]*512
    for j, pos in enumerate(positions):
        x = base ^ mix(j, axes)
        tape = worlds(ring[0] ^ k.translate(x))[0][1]
        bits[pos] = (tape >> INDEX[4217]) & 1
    return bits


def run(folder):
    m = Machine(folder)
    light = physical()
    assert light == [v & 1 for v in m.addr]
    for w in m.rules:
        clock = Clock(dict(W=w, beat=m.data['beat']))
        d = train(source(w, m.beat), 2)
        for x in (0, 220, 447, 511):
            y = clock.run(x, m.forward)
            assert clock.run(d[y], m.backward) == m.actions(w)[0][x]

    # The rule index is used here for storing and checking the experiment.
    # The exchange itself receives only the permutation and the head position.
    swap, step, signal = [], [], []
    for i, w in enumerate(m.rules):
        for x in range(512):
            v, y = m.exchange(w, x)
            j = m.rules.index(v)
            assert light[y] == i and light[x] == j and m.addr[x] >> 1 == m.addr[y] >> 1
            signal.append(light[y])
            swap.append(512*j + y)
            q, t = m.tick(w, x)
            assert q == v
            step.append(512*j + t)
    assert all(swap[y] == x for x, y in enumerate(swap))

    lengths = []
    bits = []
    for r in cycles(step):
        lengths.append(len(r))
        bits.extend(signal[x] for x in r)
    (folder/'carrier.bin').write_bytes(sum(b << i for i, b in enumerate(bits)).to_bytes(128, 'little'))
    pack(folder/'carrier.json', dict(lengths=lengths, step=step))
    print('exchange', len(swap), 'TWT', lengths)


if __name__ == '__main__':
    run(Path(sys.argv[1]))
