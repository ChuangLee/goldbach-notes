"""M51 with independently named left and right positions. No diagonal input."""
from collections import Counter
from math import isqrt, log2
import json


def primes(n):
    live = bytearray([1])*(n+1)
    for i in range(2, n+1):
        if live[i]:
            yield i
            live[i*i::i] = bytes(len(range(i*i, n+1, i)))


def words(w):
    # b=6, x=1 mod 6, sqrt(N) < x < W/2. Every endpoint exceeds the sieve limit.
    assert w % 6 == 0 and w >= 120
    root = isqrt(6*w)
    first = 1 + (root+5)//6*6
    count = len(range(first, w//2, 6))
    free = bytearray([1])*count
    slots = [free.copy() for _ in range(12)]
    for p in primes(root):
        if p <= 3:
            continue
        inv = pow(6, -1, p)
        if w % p == 0:
            i = -first*inv % p
            free[i::p] = bytes(len(range(i, count, p)))
            continue
        for lane, offset in zip(slots, [*range(6), *range(-6, 0)]):
            # The right endpoint is -(x+offset*W).
            i = -(first+offset*w)*inv % p
            lane[i::p] = bytes(len(range(i, count, p)))
    # A separate permutation of either side preserves every returned statistic.
    # Use different orders before any joint evaluation.
    order = [4, 1, 2, 5, 0, 3, 9, 11, 6, 7, 10, 8]
    return Counter(row[:-1] for row in zip(*(slots[i] for i in order), free) if row[-1])


def collisions(freq, b):
    """Sum joint collisions on two addresses without matching left to right."""
    counts = [(l, r, n) for (l, r), n in freq.items() if l and r]
    t = sum(l.bit_count()*r.bit_count()*n for l, r, n in counts)
    energy = sum(n*m*(l & u).bit_count()*(r & v).bit_count()
                 for l, r, n in counts for u, v, m in counts)
    if not t:
        return dict(T=0, E=0, forced=0)
    assert b*b*energy >= t*t
    # Smallest integer at least (T - sqrt((b-1)*(b*b*E-T*T)))/b.
    gap = (b-1)*(b*b*energy-t*t)
    floor = max(0, (t-isqrt(gap)+b-1)//b)
    return dict(T=t, E=energy, effective=round(t*t/energy, 6),
                H2=round(log2(t*t/energy), 7), cap=b*(b-1),
                excess=t*t-b*(b-1)*energy, forced=floor,
                cells_forced=max(0, (t*t+energy-1)//energy-b*(b-1)))


def summary(n, w, freq):
    b = 6
    mass = sum(freq.values())
    single = {(l, r): v for (l, r), v in freq.items() if l.bit_count() == r.bit_count() == 1}
    return dict(N=n, W=w, addresses=mass, patterns=len(freq),
                support_cap=3**b, entropy_cap=round(b*log2(3), 7),
                H=round(sum((v/mass)*log2(mass/v) for v in freq.values()), 7),
                all_hits=collisions(freq, b), one_each=collisions(single, b))


def read(w):
    freq = {(sum(x << i for i, x in enumerate(row[:6])),
             sum(x << i for i, x in enumerate(row[6:]))): v for row, v in words(w).items()}
    return summary(6*w, w, freq)


def split(n):
    """Free the stride from N. Keep each left endpoint strictly below N/2."""
    assert n >= 2520 and n % 2 == 0
    w = 210*(n//2520)
    ps = set(primes(n))
    freq = Counter()
    for x in range(3, w, 2):
        left = sum(1 << i for i, a in enumerate((4, 1, 2, 5, 0, 3)) if x+a*w in ps)
        right = sum(1 << i for i, a in enumerate((3, 5, 0, 1, 4, 2)) if n-x-a*w in ps)
        freq[left, right] += 1
    return summary(n, w, freq)


if __name__ == '__main__':
    widths = [6**i for i in range(4, 10)] + [180180, 116396280]
    print(json.dumps(dict(free=[split(n) for n in (65528, 65536, 65542)],
                          tiled=[read(w) for w in widths]), indent=2))
