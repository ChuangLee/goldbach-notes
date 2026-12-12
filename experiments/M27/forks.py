"""Find the tiny set that escapes a simultaneous reset, with no enumeration of prefixes."""
from pathlib import Path
import sys

from loom import (B, BIG, C, DELAY, FULL, G, S, W, address, combine, eliminate,
                  names, null, orbit, read, register, save, step)


def advance(x, mode=0, extra=0, steps=DELAY):
    z = address(x)
    for _ in range(steps):
        z, mode = step(z, mode, extra)[:2]
    return register(z), mode


def probes(deltas):
    # Pick once, in book order, without inspecting individual starting words.
    basis, ids, patterns = [], [], {}
    for i, row in enumerate(B):
        r = read(row, deltas)
        if r:
            patterns.setdefault(r, i)
        if not eliminate(basis+[r])[1]:
            basis.append(r)
            ids.append(i)
    assert len(ids) == len(deltas)
    return ids, patterns


def build(dest):
    assert G & (C | ((1 << DELAY)-1)) == 0
    # For the low DELAY bits the first bank previews x -> x >> 1.
    # Find all previews the entire small book mistakes for stillness.
    hidden = null([r ^ (r << 1) for r in S], DELAY)
    ids, patterns = probes([x ^ (x >> 1) for x in hidden])
    watch = sum(1 << j for j in ids)
    forks, entries = [], set()
    for code in range(1, 1 << len(hidden)):
        x = combine(code, hidden)
        z = address(x)
        _, bank, flip, preview = step(z, 0, check=True)
        assert flip and bank == 1 and register(preview) == x >> 1
        changed = read(x ^ (x >> 1), B)
        assert changed & watch
        # Restore the lost bits. Check that no earlier stall intercepts them.
        length = DELAY-x.bit_length()
        seeds = [(x << length) | u for u in range(1 << length)]
        assert not entries.intersection(seeds)
        entries.update(seeds)
        outs = set()
        for u in seeds:
            assert advance(u, steps=length) == (x, 0)
            outs.add(advance(u))
            assert advance(u, extra=watch) == (0, 0)
        (out, phase), = outs
        path, pre, flips = orbit(address(seeds[0]), 0)
        assert flips == [length] and phase == 1
        cycle = [hex(v) for v, _ in path[pre:]]
        assert all(set(cycle).isdisjoint(other['attractor']) for other in forks)
        assert read(C | x, S) == read(C | (x >> 1), S)
        forks.append(dict(x=hex(x), z=hex(z), preview=hex(preview), turn=length,
                          seeds=list(map(hex, seeds)), small=hex(read(C | x, S)),
                          changes=hex(changed), weight=changed.bit_count(),
                          probe=hex(changed & watch), out=[hex(out), phase],
                          entry=pre, period=len(path)-pre,
                          dark=hex(FULL ^ register(path[pre][0])), attractor=cycle))
    size = 1 << (DELAY-1)
    # Sample the large branch through the actual pair switches.
    for u in (size, size+1, 2*size-1):
        assert u not in entries and advance(u) == (0, 0)
    per_probe = []
    for pattern, j in patterns.items():
        lost = [hex(u) for u in sorted(entries) if advance(u, extra=1 << j) != (0, 0)]
        per_probe.append(dict(index=j, pair=names(BIG, j), pattern=pattern, escape=lost))
    data = dict(width=W, span=[hex(size), hex(2*size)], size=size,
                hidden=list(map(hex, hidden)), hit=hex(address(0)), hit_round=DELAY,
                coalesced=size-len(entries), escape=len(entries), forks=forks,
                probes=per_probe, watch=hex(watch))
    save(dest/'forks.json', data)
    print('collapse', size-len(entries), 'escape', len(entries), 'probes', per_probe)
    print([(v['x'], v['weight'], v['turn'], v['entry'], v['period']) for v in forks])


if __name__ == '__main__':
    build(Path(sys.argv[1]))
