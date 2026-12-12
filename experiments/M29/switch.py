"""Let three observers run, then give the receiver a tape with two bits missing."""
from pathlib import Path
import json
import sys

from braid import SWAP, Incompatible, moved, positions, recover, turn, write_tape
from plane import HERE, SIZE, letters, receive, singlets
from echo import parity, read, save


def collapse(edges):
    # In a common translation, an isolated contact changes its action by
    # a complement. Branch only on a new independent complement bit.
    alphabet = {p: SWAP[w] for p, w in edges.items()}
    basis, probes = {}, []
    for n, p, q, row in singlets(edges):
        coeff = 0
        while row and row.bit_length()-1 in basis:
            v, c = basis[row.bit_length()-1]
            row ^= v
            coeff ^= c
        if row:
            bit = 1 << len(basis)
            basis[row.bit_length()-1] = row, coeff ^ bit
            coeff = bit
        action = [moved(alphabet, [(p, q)], j) for j in range(3)]
        probes.append([n, coeff, action])
        turns = []
        for word in range(1 << len(basis)):
            eyes = [0, 1, 2]
            for step, (_, selector, taps) in enumerate(probes, 1):
                change = parity(word & selector)
                eyes = [turn(c, taps[c] ^ change) for c in eyes]
                if len(set(eyes)) == 1:
                    turns.append([step, eyes[0]])
                    break
            else:
                break
        else:
            return dict(probes=probes, rank=len(basis), coalesce=turns)
    raise ValueError('observers still separated')


def rotate(edge, k):
    return (edge & 8) | sum(((edge >> j) & 1) << ((j+k) % 3) for j in range(3))


def switch(dest):
    base = (dest/'pulse.bin').read_bytes()
    data = json.loads((dest/'return.json').read_text())
    points = [int(x, 16) for x in data['ring']]
    physical = [int(x, 16) for x in data['plane']]
    edges = letters(physical)
    report = collapse(letters(points))
    effects = []
    for start in range(3):
        out = write_tape(edges, SIZE, start)
        effects.append([2*(i+1) for i in positions(int.from_bytes(out, 'little') ^
                                                   int.from_bytes(base, 'little'))])
    erased = sorted(set().union(*effects))
    # Every fill gets the same decoder, with eye 0 and no old labels.
    graft = json.loads((HERE.parent/'M28/graft.json').read_text())
    chart = [int(x, 16) for x in graft['encode']]
    closed = []
    trials = []
    for mask in range(1 << len(erased)):
        flipped = [s for j, s in enumerate(erased) if mask >> j & 1]
        word = bytearray(base)
        for s in flipped:
            i = s//2-1
            word[i//8] ^= 1 << (i%8)
        try:
            other = dict(recover(bytes(word))['edges'])
        except Incompatible as err:
            trials.append(dict(flipped=flipped, stopped_at=err.args[0]))
            continue
        phase, = [k for k in range(3) if all(rotate(v, k) == other[p] for p, v in edges.items())]
        reply = receive(other, word)
        ring = [int(x, 16) for x in reply['ring']]
        errors = [hex(read(z, chart) ^ target) for z, target in zip(ring, ring[1:3]+ring[:1]+ring[3:])]
        if all(e == '0x0' for e in errors):
            closed.append(reply['ring'])
        trials.append(dict(flipped=flipped, phase=phase,
                           changed=sum(other[p] != v for p, v in edges.items()),
                           plane=reply['plane'], return_shift=hex(points[3] ^ ring[3]),
                           mismatch=errors))
    assert closed == [[hex(x) for x in points]]
    report.update(eyes=effects, erased=erased, trials=trials)
    save(dest/'switch.json', report)
    print('eyes', effects, 'rank', report['rank'], 'latest', len(report['probes']))
    print('fills', [(t['flipped'], t.get('phase'), t.get('changed')) for t in trials])


if __name__ == '__main__':
    switch(Path(sys.argv[1]))
