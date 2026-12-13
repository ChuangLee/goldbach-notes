"""Pair edits by the two locations at which they are audible."""
from math import isqrt
from pathlib import Path
import json
import sys

from relay import encode


def anchors(n):
    p = bytearray(b'\1') * n
    p[:2] = bytes(2)
    for i in range(2, isqrt(n)+1):
        if p[i]:
            p[i*i::i] = bytes(len(p[i*i::i]))
    h = n//2
    assert not p[h]
    return [d for d in range(1, h-1) if p[h-d] and p[h+d]]


def events(ds, available):
    # Remove arithmetic names at the boundary, even for the response locations.
    names = {}
    for a, u in enumerate(ds):
        if a not in available:
            continue
        for b in range(a):
            if a not in available:
                break
            if b in available:
                v = ds[b]
                yield a, b, names.setdefault(u-v, len(names)), names.setdefault(u+v, len(names))


def rectangles(stream, available):
    rows, cols = {}, {}
    for u, v, x, y in stream:
        row = rows.setdefault(x, {})
        col = cols.setdefault(y, {})
        done = False
        for t, first in col.items():
            if not available.issuperset(first):
                continue
            other = rows[t]
            for z, second in row.items():
                if z not in other:
                    continue
                edges = [(u, v), second, first, other[z]]
                used = {d for pair in edges for d in pair}
                if len(used) == 8 and used <= available:
                    available -= used
                    yield edges
                    done = True
                    break
            if done:
                break
        if not done:
            row[y] = col[x] = (u, v)


def build(n, folder):
    ds = anchors(n)
    free = set(range(len(ds)))
    blocks = [[(ds[i], ds[j]) for i, j in edges]
              for edges in rectangles(events(ds, free), free)]
    single = [ds[i] for i in sorted(free)]
    # One control for each block, one per unmatched pair.
    # Reserve the final label and its neighbour for an intermediate state.
    need = 4*len(blocks) + len(single)
    size = 4
    while 3*size//4 < need+1 or size//4 < 4*((len(blocks)+2)//3)+1:
        size *= 2
    assert len(single) >= 8
    lanes = [iter(range(i, size-3, 4)) for i in (1, 2, 3)]
    bank = []
    for k, edges in enumerate(blocks):
        for (u, v), sign in zip(edges, (1, -1, -1, 1)):
            c = next(lanes[k % 3])
            bank.extend([(u, c, 1, k), (v, c, sign, k)])
    labels = iter(sorted(c for lane in lanes for c in lane))
    for j, d in enumerate(single):
        c = size-3 if j+1 == len(single) else next(labels)
        bank.append((d, c, 1, len(blocks)+j))
    assert sorted(d for d, *_ in bank) == ds
    raw = encode(n, size, bank)
    (folder/'board.bin').write_bytes(raw)
    data = dict(center=n, pairs=len(ds), rectangles=len(blocks), singles=len(single),
                labels=need, rows=size, first=blocks[0])
    (folder/'layout.json').write_text(json.dumps(data, separators=(',', ':'))+'\n')
    print(data)


if __name__ == '__main__':
    build(int(sys.argv[2]) if len(sys.argv) > 2 else 120120, Path(sys.argv[1]))
