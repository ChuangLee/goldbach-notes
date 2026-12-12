"""A payload hidden in simultaneous translations of the four addresses."""
from pathlib import Path
import json
import sys

from braid import SWAP, groups, march, moved, turn, write_tape

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'M26'))
from echo import frames, label, mask, odd, parity, raw, save, solve, worlds

SIZE = 16400
INDEX = {label(i): i for i in range(raw[1].bit_length())}


def letters(points):
    tape = [worlds(z)[0][1] for z in points]
    out = {}
    for p, i in INDEX.items():
        if raw[1] >> i & 1:
            w = sum(((x >> i) & 1) << j for j, x in enumerate(tape))
            if w in SWAP:
                out[p] = w
    return out


def observer(p):
    return sum(((pair[1] >> INDEX[p]) & 1) << j for j, pair in enumerate(frames))


def response(p):
    w = observer(p)
    return (w >> 1) ^ ((mask >> 1) if w & 1 else 0)


def singlets(edges):
    pairs = groups(edges)
    end = SIZE+(max(pairs)-min(pairs))//2
    for n in march(pairs, SIZE, end):
        if len(pairs.get(n, ())) != 1:
            break
        p, q = pairs[n][0]
        # Complementing the big edge flips the answer. Complementing
        # the small edge also flips it if they meet at one vertex.
        row = response(q)
        if (edges[p] & edges[q]).bit_count() == 1:
            row ^= response(p)
        yield n, p, q, row


def arrange(edges, message=None):
    # With no message this reconstructs just the slot schedule. Dependence
    # is invariant under complementing any subset of the edge labels.
    table = {p: SWAP[w] for p, w in edges.items()}
    basis, slots, eye = {}, [], 0
    for n, p, q, row in singlets(edges):
        offset = moved(table, [(p, q)], eye)
        while row and row.bit_length()-1 in basis:
            v, bit = basis[row.bit_length()-1]
            row ^= v
            offset ^= bit
        answer = offset
        if row:
            if message is not None:
                answer = (message >> len(slots)) & 1
            basis[row.bit_length()-1] = row, answer ^ offset
            slots.append(n)
        eye = turn(eye, answer)
    assert len(slots) == len(frames)-1
    value = 0
    for j in sorted(basis):
        row, offset = basis[j]
        value |= (parity(value & row) ^ offset) << j
    return slots, (value << 1) | parity(value)


def transmit(points, message):
    before = letters(points)
    slots, change = arrange(before, message)
    after = letters([z ^ change for z in points])
    assert before.keys() == after.keys()
    assert all(before[p] ^ after[p] in (0, 15) for p in before)
    tape = write_tape(after, SIZE)
    assert extract(tape, slots) == message
    return tape, change, sum(before[p] != after[p] for p in before)


def extract(tape, slots):
    bits = int.from_bytes(tape, 'little')
    return sum(((bits >> (s//2-1)) & 1) << j for j, s in enumerate(slots))


def receive(edges, tape):
    slots, _ = arrange(edges)
    message = extract(tape, slots)
    rows = [observer(p) for p in edges]
    points = [solve(rows, sum(((w >> j) & 1) << i for i, w in enumerate(edges.values())))
              for j in range(4)]
    assert letters(points) == edges
    # The protocol uses the original fixed point as a return address.
    fixed = odd(message << 1)
    delta = points[3] ^ fixed
    original = [x ^ delta for x in points]
    return dict(slots=slots, payload=hex(message), plane=list(map(hex, points)),
                delta=hex(delta), ring=list(map(hex, original)))


if __name__ == '__main__':
    dest = Path(sys.argv[2])
    if sys.argv[1] == 'send':
        rings = json.loads((HERE.parent/'M28/ring.json').read_text())['rings']
        points = [int(t, 16) for orbit in rings for t in orbit]
        data, shift, count = transmit(points, points[-1] >> 1)
        (dest/'pulse.bin').write_bytes(data)
        print('emit', len(data), hex(shift), count)
    elif sys.argv[1] == 'read':
        edges = dict(json.loads((dest/'edges.json').read_text())['edges'])
        decoded = receive(edges, (dest/'pulse.bin').read_bytes())
        save(dest/'return.json', decoded)
        print('return', decoded['payload'], decoded['ring'])
