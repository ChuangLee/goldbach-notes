"""Score anonymous response coordinates. The selector has no numerical site labels."""
from collections import Counter, defaultdict
from math import gcd
from random import Random

from loom import EDGE, OFFSETS


def delta(p, word, t):
    return sum((1-2*p[x])*p[t-x] for x in word if 0 < t-x < len(p))


def record(n, p, words):
    owner = {x: i for i, w in enumerate(words) for x in w}
    assert len(owner) == sum(map(len, words))
    channels = [n-d for d in range(-EDGE, EDGE+1, 2) if d and d not in OFFSETS]
    Random(43).shuffle(channels)
    solo, joint, mates = [], [], []
    for i, word in enumerate(words):
        assert 2*sum(p[x] for x in word) == len(word)
        assert all(delta(p, word, n-d) == 0 for d in [0]+OFFSETS)
        assert not any(n-d-x in owner for x in word for d in OFFSETS)
        (x,) = [x for x in word if n-x in owner]
        assert p[x] != p[n-x]
        mates.append(owner[n-x])

        mask = 0
        touch = defaultdict(Counter)
        for k, t in enumerate(channels):
            if delta(p, word, t):
                mask |= 1 << k
            for x in word:
                y = t-x
                if y in owner:
                    touch[owner[y]][k] += (1-2*p[x])*(1-2*p[y])
        solo.append(mask)
        joint.append({j: {k: v for k, v in hits.items() if v}
                      for j, hits in touch.items()})
    return channels, solo, joint, mates


def discover(solo, joint, mates):
    # For a fixed read action r, a writer j and a channel k form an address.
    # Reject the centre mate. Keep a mutually noninterfering set of addresses.
    best = []
    for r, peers in enumerate(joint):
        options = []
        for j, hits in peers.items():
            if j == mates[r]:
                continue
            blocked = solo[j] | sum(1 << k for k in hits)
            for k, v in hits.items():
                if abs(v) == 1 and not ((solo[r] | solo[j]) >> k & 1):
                    options.append((j, k, v, blocked))

        def extend(found, tail):
            nonlocal best
            if len(found) > len(best):
                best = found
            while len(found)+len(tail) > len(best):
                a = tail.pop()
                extend(found+[(r,)+a[:3]], [b for b in tail
                       if not (a[3] >> b[1] & 1 or b[3] >> a[1] & 1)])

        extend([], options)
    return best


def extrapolate(n, p, words, channels, addresses):
    r = addresses[0][0]
    button = words[r]
    sample = [channels[k] for _, _, k, _ in addresses]
    sites = [x for _, j, _, _ in addresses for x in words[j]]
    stride = gcd(*(t-sample[0] for t in sample))
    step = gcd(*(x-sites[0] for x in sites))
    bank = [j for j, w in enumerate(words) if len(w) == 2 and min(w) > n//2
            and all((y-sites[0]) % step == 0 and n-y not in button for y in w)]
    # Leave the entire discovery window behind. No access to the message.
    rows = defaultdict(Counter)
    for x in button:
        for j in bank:
            for y in words[j]:
                t = x+y
                if t >= n-EDGE or (t-sample[0]) % stride:
                    continue
                if delta(p, button, t):
                    continue
                rows[t][j] += (1-2*p[x])*(1-2*p[y])
    rows = {t: row for t, row in rows.items()
            if not any(delta(p, words[j], t) for j in bank)}
    assert all(1 <= len(row) <= 2 and all(abs(v) == 1 for v in row.values())
               for row in rows.values())

    # A signed index points to a bit read earlier. Zero means no previous term.
    known, recipe = {}, []
    while True:
        before = len(known)
        for t, row in sorted(rows.items()):
            missing = row.keys()-known.keys()
            if len(missing) == 1:
                j = missing.pop()
                prev = sum(s*known[i] for i, s in row.items() if i != j)
                recipe.append((t, row[j], prev))
                known[j] = len(recipe)
        if len(known) == before:
            break
    meta = dict(stride=stride, site_step=step, bank=len(bank), rows=len(rows),
                row_sizes=dict(Counter(map(len, rows.values()))),
                width=len(recipe), interval=[min(rows), max(rows)])
    return list(known), recipe, meta
