"""Change the low half without changing the entire programmed 22-channel response."""
from collections import defaultdict
from random import Random

from listen import delta
from loom import EDGE, OFFSETS
from read import counts, encode


def controls(folder, n, p, words, button, keys, rows):
    protected = [n-d for d in [0]+OFFSETS]
    tests = [t for t, _, _ in rows]
    locked = {x for w in words for x in w}
    locked.update(t-x for w in words for x in w if x > n//2 for t in protected)
    locked.update(t-x for t in tests for x in button)
    groups = defaultdict(list)
    # Keep the exceptional prime 3 in place in both controls.
    for x in range(5, n//2-EDGE, 2):
        if x not in locked:
            groups[tuple(p[t-x] for t in protected)].append(x)

    out = {}
    for name, step in [('free', 1), ('mod6', 6)]:
        rng = Random(39)
        q = p.copy()
        for group in groups.values():
            bins = defaultdict(list)
            for x in group:
                bins[x % step].append(x)
            for bucket in bins.values():
                sites = bucket.copy()
                rng.shuffle(sites)
                for x, y in zip(bucket, sites):
                    q[x] = p[y]
        assert counts(q, protected) == counts(p, protected)
        assert all(delta(q, word, t) == 0 for word in words for t in protected)
        assert all(delta(q, button, t) == 0 for t in tests)
        quiet = 0
        witness = None
        for t in tests:
            for j in keys:
                change = delta(q, words[j], t)
                if change:
                    if witness is None:
                        witness = [t, j, change]
                    break
            else:
                quiet += 1
        (folder/(name+'.bin')).write_bytes(encode(q))
        out[name] = dict(changed=sum(a != b for a, b in zip(p, q)),
                         quiet=quiet, first_leak=witness)
    return out
