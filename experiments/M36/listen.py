"""Listen directly to the 2048 physical rows; no knowledge of the packing."""
from math import comb, gcd, log
import json
from pathlib import Path
import sys

from relay import columns, load, row, select


def hear(board, masks):
    # Each affected column has mean one. All other sites are fixed at one.
    # Count each unordered unequal pair once. The equal-site channel is separate.
    n, size, bank = board
    assert len(masks) == 2*len(bank)
    assert all(v.bit_count()*2 == size for v in masks.values())
    offsets = {}
    earlier = []
    for x, a in masks.items():
        for y, b in earlier:
            shift = 4*(a & b).bit_count() - size
            if shift:
                offsets[x+y] = offsets.get(x+y, 0) + shift
        earlier.append((x, a))
    assert all(d % size == 0 for d in offsets.values())
    return {s: offsets[s]//size for s in sorted(offsets) if offsets[s]}


def profile(n, k):
    # R9, all a,b >= 2. Average the polynomial first, then take the ratio.
    om = bytearray(n)
    for p in range(2, n):
        if om[p]:
            continue
        q = p
        while q < n:
            for x in range(q, n, q):
                om[x] += 1
            q *= p
    bins = [0]*(2*max(om))
    for x in range(2, n-1):
        bins[om[x]+om[n-x]-2] += 1
    assert bins[0] == 2*k
    t = 1/(2*log(log(n)))
    rest = [v*t**i for i, v in enumerate(bins) if i]
    tail = sum(comb(j, 3)*x for j, x in enumerate(rest))
    while not bins[-1]:
        bins.pop()
    return dict(ordered=bins, tail=round(tail, 7), first_positive=int(tail//2)+1,
                ratio=[round((2*s-tail)/(2*s+sum(rest)), 7) for s in (0, k, 2*k)])


def prefix(board, masks):
    # Retain the upstream off-centre window, exposing its cutoff one site at a time.
    n, size, bank = board
    m = n+bank[0][0]-bank[1][0]
    changes = []
    for x, bits in sorted(masks.items()):
        if m-x in masks and m <= 3*x <= 2*m and gcd(m, x) == 1:
            delta = 4*(bits & masks[m-x]).bit_count() - size
            if delta:
                changes.append([x, delta//size])
    return dict(target=m, jumps=changes)


def experiment(folder):
    board = load(folder)
    n, size, bank = board
    k = len(bank)
    report = {}
    report['R9'] = profile(n, k)
    cut = report['R9']['first_positive']
    for level in (0, cut-1, cut, k, 2*k):
        data = columns(board, select(bank, level))
        for r in (0, 1, 2, 3, size-1):
            assert row(board, level, r) == {x: 2*((bits >> r) & 1) for x, bits in data.items()}
        delta = hear(board, data)
        print(level, delta, flush=True)
        assert delta == ({n: level-k} if level != k else {})
        report[str(level)] = delta
        if level == 0:
            report['prefix'] = prefix(board, data)

    zero = select(bank, 0)
    histories = columns(board, zero, exchange_before=True)
    for i, name in enumerate(('stored', 'reader')):
        delta = hear(board, {x: pair[i] for x, pair in histories.items()})
        print(name, delta, flush=True)
        assert set(delta) <= {n}
        report[name] = delta
    assert report['stored'] == report['0'] and report['reader'] != report['stored']

    broken = zero[:]
    broken[:2] = [1, 1]
    leak = hear(board, columns(board, broken))
    print('broken', leak, flush=True)
    assert len(leak) == 3
    report['broken'] = leak
    print(report['R9'])
    (folder/'delta.json').write_text(json.dumps(report, separators=(',', ':'))+'\n')


if __name__ == '__main__':
    experiment(Path(sys.argv[1]))
