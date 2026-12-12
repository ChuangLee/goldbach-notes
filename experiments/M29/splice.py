"""Refit two decoded rings with a single shared pair outside the original sum."""
from collections import Counter
from pathlib import Path
import json
import sys

from plane import HERE, SIZE
from echo import label, live, pairs_for, save, worlds


def speak(port, tape):
    return sum(((w >> port) & 1) << j for j, w in enumerate(tape))


def refit(delta, points, old):
    # Keep the original phase order for both rotations. A cyclic change of
    # the first three addresses leaves the matching problem unchanged.
    inputs = [x ^ delta for x in points]
    outputs = inputs[1:3]+inputs[:1]+inputs[3:]
    lights = [worlds(x)[0][1] for x in inputs]
    target = [speak(j, outputs) for j in range(len(old))]
    available = {(i, j): speak(i, lights) & speak(j, lights)
                 for i, j in pairs_for(1, SIZE)}
    missing = Counter(target)-Counter(available.values())
    assert sum(missing.values()) == 1
    # Keep correct slots. Match the remaining ones in increasing endpoint order.
    placed = {k: pair for k, pair in enumerate(old) if available[pair] == target[k]}
    used = set(placed.values())
    kept = len(used)
    for k, code in enumerate(target):
        if k not in placed:
            for pair, value in available.items():
                if code == value and pair not in used:
                    placed[k] = pair
                    used.add(pair)
                    break
    hole, = set(range(len(old)))-placed.keys()
    word = target[hole]
    return dict(delta=hex(delta), hole=hole, code=word, kept=kept,
                demand=target.count(word), supply=list(available.values()).count(word),
                placed=placed, lights=lights, outputs=outputs)


def bridge(items):
    used = {i for item in items for pair in item['placed'].values() for i in pair}
    for gap in range(2, SIZE, 2):
        for n in (SIZE-gap, SIZE+gap):
            for a, b in pairs_for(1, n):
                if a in used or b in used:
                    continue
                if all(speak(a, r['lights']) & speak(b, r['lights']) == r['code'] for r in items):
                    return a, b
    raise ValueError('no common pair')


def build(dest):
    old = [tuple(v) for v in json.loads((HERE.parent/'M28/graft.json').read_text())['addresses']]
    points = [int(v, 16) for v in json.loads((dest/'return.json').read_text())['ring']]
    trials = json.loads((dest/'switch.json').read_text())['trials']
    items = [refit(int(t['return_shift'], 16), points, old) for t in trials if t.get('phase')]
    pair = bridge(items)
    for item in items:
        lights = item.pop('lights')
        item['contacts'] = [speak(i, lights) for i in pair]
        placed = item.pop('placed')
        placed[item['hole']] = pair
        ports = [placed[i] for i in range(len(old))]
        assert len({i for port in ports for i in port}) == 2*len(old)
        assert [live(w, ports) for w in lights] == item.pop('outputs')
        item['ports'] = ports
    primes = list(map(label, pair))
    save(dest/'splice.json', dict(bridge=primes, total=sum(primes), variants=items))
    print('splice', primes, [(v['hole'], v['demand'], v['supply']) for v in items])


if __name__ == '__main__':
    build(Path(sys.argv[1]))
