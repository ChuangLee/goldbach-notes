"""Run the paired symbols without M17 or the wire graph. Each term forbids a joint choice."""
from collections import Counter
from functools import cache
from pathlib import Path
import json
import sys


def variables(terms):
    return {x//2 for term in terms for x in term}


def put(terms, x):
    return tuple(sorted(tuple(y for y in term if y != x)
                        for term in terms if x ^ 1 not in term))


@cache
def ways(terms):
    if not terms:
        return 1
    if not terms[0]:
        return 0
    degree = Counter(x//2 for term in terms for x in term)
    unit = next((t[0] for t in terms if len(t) == 1), None)
    root = max(degree, key=degree.get)*2
    options = (unit ^ 1,) if unit is not None else (root, root+1)
    total = 0
    for x in options:
        smaller = put(terms, x)
        # A choice can also release symbols not mentioned by any remaining term.
        released = len(degree) - 1 - len(variables(smaller))
        total += ways(smaller) << released
    return total


def drive(loom, pins):
    """Transmit a partial word, leaving all undecided ports blank."""
    on = set(pins)
    while True:
        before = len(on)
        if any(x ^ 1 in on for x in on):
            return None
        for term in loom['forbid']:
            left = set(term) - on
            if not left:
                return None
            if len(left) == 1:
                on.add(left.pop() ^ 1)
        if len(on) == before:
            break
    field = list(loom['base'])
    for i, x in enumerate(loom['ports']):
        if x >= 0:
            field[i] = '+' if x in on else '-' if x ^ 1 in on else '.'
    return ''.join(field)


def measure(loom):
    rules = tuple(sorted(tuple(t) for t in loom['forbid']))
    active = variables(rules)
    def count(*pins):
        assert all(x//2 in active for x in pins)
        terms = tuple(sorted(rules + tuple((x ^ 1,) for x in pins)))
        return ways(terms)

    total = count()
    counts = [count(x) if x//2 in active else total//2 for x in range(2*loom['size'])]
    rare, = [i for i, c in enumerate(counts) if c == min(counts)]
    # Follow just the first direct consequence of the rarest symbol.
    single = tuple(t for t in rules if len(t) == 2)
    partner, = [(b if a == rare else a) ^ 1 for a, b in single if rare in (a, b)]
    sectors = [[count(rare ^ i, partner ^ j) for j in (0, 1)] for i in (0, 1)]
    only_pairs = ways(single) << len(active - variables(single))
    reads = []
    for x in (rare, rare ^ 1, partner, partner ^ 1):
        field = drive(loom, [x])
        reads.append(dict(x=x, changed=loom['base'].count('.')-field.count('.'), field=field))
    return dict(active=len(active), independent=loom['size']-len(active),
                total=total, pairs_only=only_pairs, counts=counts, rare=rare, partner=partner,
                sectors=sectors, reads=reads)


if __name__ == '__main__':
    program = json.loads(Path(sys.argv[1]).read_text())
    if len(sys.argv) == 2:
        result = measure(program)
        print(json.dumps(result, separators=(',', ':')))
    else:
        print(drive(program, list(map(int, sys.argv[2:]))))
