"""Only repeated triples of coordinates enter. No pair data, seed, or site table."""
import json
from collections import defaultdict
from math import isqrt
from pathlib import Path
import sys


def odd_primes(limit=1 << 17):
    bits = bytearray([1]) * limit
    for p in range(2, isqrt(limit) + 1):
        if bits[p]:
            bits[p*p::p] = bytes(len(bits[p*p::p]))
    return {p for p in range(3, limit, 2) if bits[p]}


def hear(triples):
    families = defaultdict(list)
    for a, b, c in triples:
        families[b-a, c-a].append(a)
    ranking = sorted(families, key=lambda g: (-len(families[g]), g))
    if not ranking:
        return {}
    u, v = ranking[0]
    starts = families[u, v]
    ps = odd_primes()
    candidates = {starts[0] + p for p in ps}
    first = len(candidates)
    for x in starts[1:]:
        candidates = {m for m in candidates if m-x in ps}
    return dict(gaps=[u, v], top=[len(families[g]) for g in ranking[:2]],
                one=first, shared=len(candidates),
                sums=[[m, m+u, m+v] for m in sorted(candidates)]
                if len(candidates) == 1 else [])


if __name__ == '__main__':
    print(json.dumps(hear(json.loads(Path(sys.argv[1]).read_text()))))
