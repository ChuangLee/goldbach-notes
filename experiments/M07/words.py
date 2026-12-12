"""Unpack M06 tokens. The training loader has no access to the split tape."""
import json
from pathlib import Path
import sys
from functools import lru_cache

HERE = Path(__file__).resolve().parent
M06 = HERE.parent / 'M06'
sys.path.insert(0, str(M06))
import search
sys.path.pop(0)

BOOK = json.loads((M06/'codec.json').read_text())
BANK = BOOK['bank']


def tokens(idx=BOOK['root'], path=''):
    if idx < 0:
        yield path, BOOK['leaves'][~idx]
    else:
        for bit, nxt in enumerate(BOOK['nodes'][idx][1:]):
            yield from tokens(nxt, path + str(bit))


def descendants(tree, path):
    if len(tree) == 4:
        yield path, tree
    else:
        for bit, child in enumerate(tree[1:]):
            yield from descendants(child, path + str(bit))


def extended():
    # Skip the split coordinates. Use only topology and leaf programs.
    branches = json.loads((M06/'splits.json').read_text())
    for code, prog in tokens():
        yield from descendants(branches.get(code, prog), code)


def tapes(n, programs):
    @lru_cache(None)
    def raw(mask):
        return search.raw_tape(n, [g for i,g in enumerate(BANK) if mask>>i & 1])

    @lru_cache(None)
    def graph(e, j):
        return list(search.events(n, e, j))

    for code, (e, j, op, mask) in programs:
        yield code, search.apply(raw(mask), graph(e, j), op)
    graph.cache_clear()
    raw.cache_clear()


def lanes(tape):
    return tuple(bytes(tape[r::16]) for r in range(1,16,2))


def bits(v):
    return int(v[::-1].translate(BINARY), 2)


BINARY = bytes.maketrans(bytes([0,1]), b'01')


def stretch(v):
    out = bytearray(2*len(v))
    out[::2] = v
    return int.from_bytes(out, 'little')


def multiply(a, b, width):
    z = ((a*b) & ((1 << (16*width))-1)).to_bytes(2*width, 'little')
    return bits(z[::2].translate(PARITY))


PARITY = bytes(i%2 for i in range(256))


def prepare(tape):
    seq = lanes(tape)
    return tuple(stretch(v) for v in seq), tuple(bits(v) for v in seq)


def mix(values, mask):
    result = 0
    while mask:
        idx = mask & -mask
        result ^= values[idx.bit_length()-1]
        mask ^= idx
    return result


def stage(data, reg, op, width):
    packed, local = data
    a,b,c = op
    prev = stretch(format(reg, f'0{width}b')[::-1].encode().translate(bytes.maketrans(b'01', bytes([0,1]))))
    return multiply(mix(packed,a) ^ prev, mix(packed,b), width) ^ mix(local,c)


def registers(data, ops, width):
    state, out = 0, []
    for op in ops:
        state = stage(data, state, op, width)
        out.append(state)
    return out


def block(states, start, width=256):
    return sum(((v >> start) & ((1<<width)-1)) << (j*width) for j,v in enumerate(states))
