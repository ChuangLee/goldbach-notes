"""Realize the same edit either in a world or in the choice of rows to read."""
from collections import Counter
from pathlib import Path
from struct import Struct
import sys

HERE = Path(__file__).resolve().parent
HEADER = Struct('<IHH')
ITEM = Struct('<HHbH')


def encode(n, size, bank):
    return HEADER.pack(n, size, len(bank)) + b''.join(ITEM.pack(*t) for t in bank)


def load(folder=HERE):
    data = (folder/'board.bin').read_bytes()
    n, size, count = HEADER.unpack_from(data)
    bank = list(ITEM.iter_unpack(data[HEADER.size:]))
    assert len(bank) == count
    return n, size, bank


def select(bank, k):
    """k is the desired mean number of unordered pairs at the centre."""
    if not 0 <= k <= 2*len(bank):
        raise ValueError('target out of range')
    groups = Counter(g for _, _, _, g in bank)
    program = []
    for g, count in sorted(groups.items()):
        take = min(k//(2*count), 1)
        k -= take*2*count
        program.append(1 if take else -1)
    if k:
        assert k == 1 and program[-1] == -1 and count == 1
        program[-1] = 0
    return [program[g] for _, _, _, g in bank]


def address(c, action, r):
    if action == 1:
        return r
    if action == 0:
        return r ^ ((r >> 1) & 1)
    return r ^ (c & -c)


def sign(c, r):
    return 1 - 2*((c & r).bit_count() & 1)


def row(board, k, r):
    """Sparse overrides of unit weight at every site, in increasing distance order."""
    n, size, bank = board
    if not 0 <= r < size:
        raise ValueError('row out of range')
    out = {}
    for (d, c, s, _), action in zip(bank, select(bank, k)):
        out[n//2-d] = 1 + s*sign(c, r)
        out[n//2+d] = 1 + s*sign(c, address(c, action, r))
    return out


def columns(board, actions, exchange_before=False):
    """One bit per row. A set bit gives weight 2, an unset bit gives 0."""
    n, size, bank = board
    full = (1 << size)-1
    masks = {}
    for bit in range(size.bit_length()-1):
        stride = 1 << bit
        masks[stride] = full // ((1 << stride)+1)

    def source(c):
        bits = full
        while c:
            digit = c & -c
            bits ^= full ^ masks[digit]
            c -= digit
        return bits

    def pull(bits, c, mode):
        if mode == 1:
            return bits
        step = c & -c
        lo = masks[step]
        changed = ((bits & lo) << step) | ((bits >> step) & lo)
        if mode == 0:
            return (bits & masks[2]) | (changed & ~masks[2])
        return changed

    def exchange(bits):
        # Swap the two low bits of each stored row address, leaving the reader alone.
        one = masks[2] & ~masks[1]
        two = one << 1
        return (bits & ~(one | two)) | ((bits & one) << 1) | ((bits & two) >> 1)

    assert len(actions) == len(bank)
    out = {}
    for (d, c, s, _), mode in zip(bank, actions):
        left = source(c) ^ (full if s < 0 else 0)
        if exchange_before:
            assert mode != 0
            # World edit followed by row exchange vs row exchange followed by reader.
            permuted = exchange(left)
            materialized = left if mode == 1 else left ^ full
            out[n//2-d] = (permuted, permuted)
            out[n//2+d] = (exchange(materialized), pull(permuted, c, mode))
            continue
        right = pull(left, c, mode)
        # Independent world edit: change the sign or change one character.
        direct = (source(c ^ 2) ^ (full if s < 0 else 0)) if mode == 0 else (
            left if mode == 1 else left ^ full)
        assert right == direct and left.bit_count() == right.bit_count() == size//2
        out[n//2-d] = left
        out[n//2+d] = right
    return out


def centre(board, actions):
    n, size, bank = board
    active = columns(board, actions)
    counts = [4*(active[n//2-d] & active[n//2+d]).bit_count() for d, *_ in bank]
    assert all(x % size == 0 for x in counts)
    return sum(counts)//size


if __name__ == '__main__':
    board = load()
    k = int(sys.argv[1])
    print('centre', board[0], 'mean', centre(board, select(board[2], k)))
    if len(sys.argv) > 2:
        import json
        print(json.dumps(row(board, k, int(sys.argv[2])), separators=(',', ':')))
