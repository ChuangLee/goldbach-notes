"""Reverse direction. Empty an entire channel with one key shared by both tapes."""
from pathlib import Path
from random import Random
import sys

from moves import (apply, broadcast, combine, discover, eliminate, fold, inputs,
                   observe, positions, reduce_word, save, split)


def bins(x):
    m, a, b = split(x)
    d = m//2
    rows = dict(fix=[], light=[], dark=[])
    for side, (y, z) in enumerate([(a, b), (b, a)]):
        sense = 0
        for j in range(d):
            # Bit j of the high part sees the reversed low prefix ending at j.
            sense = (sense << 1) | ((y >> j) & 1)
            at = j+d if side == 0 else d-1-j
            active = (z >> (d-1-j)) & 1
            kind = 'dark' if not active else 'fix' if at == 0 or at & 1 else 'light'
            rows[kind].append((sense, (y >> (j+d)) & 1, at))
    hits = observe(x)[1].bit_count()
    targets = dict(light=hits-1, dark=(a >> d).bit_count()+(b >> d).bit_count()-hits)
    return rows, targets


def insert(base, mask, bit):
    while mask:
        i = mask.bit_length()-1
        if i not in base:
            base[i] = mask, bit
            return 1
        r, w = base[i]
        mask ^= r
        bit ^= w
    return -1 if bit else 0


def plan(x, other, lock):
    d = x.bit_length()//4
    rows, targets = bins(x)
    base = {}

    def require(r, bit):
        if insert(base, r, bit) < 0:
            raise ValueError('inconsistent response')

    if lock is not None:
        t = other.bit_length()//4
        for i in range(t):
            require(sum(1 << j for j in range(i, d, t)), (lock >> i) & 1)
    for r, w, at in rows['fix']:
        require(r, w ^ int(at == 0))
    for name, total in targets.items():
        mask, bit = 0, total & 1
        for r, w, _ in rows[name]:
            mask ^= r
            bit ^= w
        require(mask, bit)

    # Give the remaining bits a balanced target. Use the other tape to break ties.
    hints = []
    rng = Random(other)
    for name, total in targets.items():
        items = rows[name].copy()
        rng.shuffle(items)
        diff = 2*total-len(items)
        for i, (r, w, _) in enumerate(items):
            hints.append((i/max(1, abs(diff)), name, r, w ^ int(diff > 0)))
    for score, _, r, bit in sorted(hints):
        if d-len(base) <= 24 or score >= 1:
            break
        insert(base, r, bit)
    return base, rows, targets


def candidates(x, other, lock=None):
    d = x.bit_length()//4
    base, rows, targets = plan(x, other, lock)
    expr, free = [], 0
    for i in range(d):
        if i not in base:
            free += 1
            expr.append(1 << free)
        else:
            r, bit = base[i]
            expr.append(combine(r ^ (1 << i), expr) ^ bit)

    # Column 0 holds the initial state. A step toggles one free column.
    keys = [sum(((s >> j) & 1) << i for i, s in enumerate(expr)) for j in range(free+1)]

    def projection(key, name, initial):
        return sum((((r & key).bit_count() ^ (w*initial)) & 1) << i
                   for i, (r, w, _) in enumerate(rows[name]))

    columns = [tuple(projection(k, name, j == 0) for name in targets)
               for j, k in enumerate(keys)]
    a, b = columns[0]
    s, t = targets.values()
    rng = Random(x ^ other)
    for step in range(1, 500001):
        h = rng.randrange(free)+1
        c, e = columns[h]
        a ^= c
        b ^= e
        keys[0] ^= keys[h]
        if a.bit_count() == s and b.bit_count() == t:
            yield keys[0], dict(free=free, step=step)


def weave(world, kernel):
    x, y = world
    size = len(kernel)
    init = broadcast(world, size)
    base, unused = eliminate([broadcast(apply(world, k), size) ^ init for k in kernel])
    small, first = next(candidates(x, y))
    for key, last in candidates(y, x, small):
        guest = apply(world, key)
        miss, phase = reduce_word(base, broadcast(guest, size) ^ init)
        if not miss:
            break
    else:
        raise ValueError('no shared broadcast found')
    assert fold(key, x.bit_length()//4) == small
    sync = apply(guest, combine(phase, kernel))
    assert broadcast(sync, size) == init
    stats = []
    for old, new, live in zip(world, guest, sync):
        trace, before = observe(old)
        trace2, after = observe(new)
        assert trace == trace2 and observe(live) == (trace, after)
        assert old.bit_count() == new.bit_count() and before.bit_count() == after.bit_count()
        assert after & 1 and all(i % 2 == 0 for i in positions(after))
        stats.append(dict(width=old.bit_length(), parity=hex(trace), old=hex(before),
                          new=hex(after), overlap=(before & after).bit_count(),
                          flips=(old ^ new).bit_count(), removed=sum(i % 2 for i in positions(before)),
                          populations=[v.bit_count() for v in (old, new, live)]))
    return dict(key=hex(key), short=hex(small), walk=[first, last], rank=len(base),
                freedom=list(map(hex, unused)), phase=hex(phase), guest=list(map(hex, guest)),
                sync=list(map(hex, sync)), stats=stats)


if __name__ == '__main__':
    dest = Path(sys.argv[1])
    words = inputs()
    machine = discover(words)
    result = weave(words, [int(v, 16) for v in machine['kernel']])
    save(dest/'machine.json', machine)
    save(dest/'worlds.json', result)
    print(machine['rank'], len(machine['kernel']), result['walk'], result['phase'])
