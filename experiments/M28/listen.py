"""Infer a visit order, a Boolean operation and its directed offsets from fates alone."""
from itertools import combinations, permutations, product
from pathlib import Path
import json
import sys


def positions(word):
    return tuple(i for i in range(word.bit_length()) if word >> i & 1)


def distances(width, q):
    return sorted({(j-i) % width for i in q for j in q if i != j})


def fate(width, order, law, q, wire):
    # Each survivor hears the other survivors in increasing cyclic distance.
    # Rule 00,01,10,11 occupies the four bits of law, low bit first.
    live = set(q)
    while True:
        size = len(live)
        for index in order:
            i = q[index]
            if i not in live:
                continue
            args = [wire[d] for d in sorted((j-i) % width for j in live if j != i)]
            bit = 0
            if args:
                bit = args[0]
                for b in args[1:]:
                    bit = (law >> (2*bit+b)) & 1
            if not bit:
                live.remove(i)
        if len(live) == size:
            return int(bool(live))


def table(width, order, law, q, out, known):
    cols = distances(width, q)
    holes = [i for i in cols if i not in known]
    rows = []
    for bits in product((0, 1), repeat=len(holes)):
        wire = {**known, **dict(zip(holes, bits))}
        if fate(width, order, law, q, wire) == out:
            rows.append(bits)
    return holes, rows


def extend(width, tabs, known, waves):
    while True:
        update = {}
        remain = []
        for cols, rows in tabs:
            rows = [row for row in rows if all(known.get(i, x) == x for i, x in zip(cols, row))]
            if not rows:
                return
            if len(rows) > 1:
                remain.append((cols, rows))
            for i, values in zip(cols, zip(*rows)):
                if i not in known and min(values) == max(values):
                    if update.setdefault(i, values[0]) != values[0]:
                        return
        if not update:
            break
        known = {**known, **update}
        tabs = remain
        waves = waves + [len(known)]
    if len(known) == width-1:
        yield sum(v << i for i, v in known.items()), waves
        return
    i = next(i for i in range(1, width) if i not in known)
    for bit in (0, 1):
        yield from extend(width, remain, {**known, i: bit}, waves+[len(known)+1])


def infer(record):
    width = record['width']
    known = {i: 1 for a in record['atoms'] for i in distances(width, positions(a))}
    bits = int(record['bits'], 16)
    evidence = [(positions(x), (bits >> i) & 1) for i, x in enumerate(record['shots'])]
    for order in permutations(range(3)):
        for law in range(16):
            tabs = []
            for q, out in evidence:
                cols, rows = table(width, order, law, q, out, known)
                if not rows:
                    break
                tabs.append((cols, rows))
            else:
                for mask, waves in extend(width, tabs, known, [len(known)]):
                    yield dict(order=list(order), law=law, wire=hex(mask), waves=waves)


def propose(record):
    width = record['width']
    models = list(infer(record))
    offsets = {i for a in record['atoms'] for i in distances(width, positions(a))}
    for q in combinations(range(width), 3):
        if not offsets.intersection(distances(width, q)):
            continue
        predictions = []
        for model in models:
            wire = {i: (int(model['wire'], 16) >> i) & 1 for i in range(1, width)}
            predictions.append(fate(width, model['order'], model['law'], q, wire))
        if len(set(predictions)) > 1:
            return dict(models=models, shot=sum(1 << j for j in q), votes=predictions)
    raise ValueError('no separating rotation')


if __name__ == '__main__':
    d = Path(sys.argv[1])
    if len(sys.argv) == 2:
        data = propose(json.loads((d/'fates.json').read_text()))
        print('candidates', len(data['models']), positions(data['shot']), data['votes'])
        name = 'ask'
    else:
        ask = json.loads((d/'ask.json').read_text())
        answer = json.loads((d/'reply.json').read_text())
        data, = [m for m, vote in zip(ask['models'], ask['votes']) if vote == answer]
        print('recovered', data)
        name = 'rule'
    (d/(name+'.json')).write_text(json.dumps(data, separators=(',', ':'))+'\n')
