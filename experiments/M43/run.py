"""Evolve repairs; then require one vacant response across both machines."""
from collections import Counter, defaultdict
from itertools import combinations, product, permutations
import json
from pathlib import Path
import sys

from fault import bits, encode, visit
from routes import live, recruit, colour

PREV = Path(__file__).resolve().parent.parent/'M42'
sys.path.insert(0, str(PREV))
from material import arithmetic, Signal
from absent import play


def routes(g, word):
    for i in range(len(g[0])):
        mask = 1 << i
        for a in word:
            i = g[a][i]
            if i < 0:
                break
            mask |= 1 << i
        else:
            yield mask


def run(folder):
    prior = json.loads((PREV/'trace.json').read_text())['transfer']
    xs = list(range(3, 97, 2))
    full = (1 << len(xs))-1
    start = sum(1 << xs.index(x) for x in prior['points'])

    def show(z):
        return [v for j, v in enumerate(xs) if z >> j & 1]

    sums, products = defaultdict(list), defaultdict(list)
    for i, j in combinations(range(len(xs)), 2):
        edge = (1 << i) | (1 << j)
        sums[xs[i]+xs[j]].append(edge)
        products[xs[i]*xs[j] % 97].append(edge)

    def read(x):
        return ({k for k, ps in sums.items() if live(ps, x)},
                {k for k, ps in products.items() if live(ps, full ^ x)})

    a0, b0 = read(start)
    base = [(0, sums[k]) for k in sorted(a0)]+[(1, products[k]) for k in sorted(b0)]
    atoms = recruit(full, start, base, 4)
    choices = []
    for d in atoms:
        a, b = read(start ^ d)
        assert a0 <= a and b0 <= b
        if a-a0 and b == products.keys() and (start ^ d).bit_count() == start.bit_count():
            choices.append((len(a-a0), d))
    _, d = max(choices)
    a, b = read(start ^ d)
    losses = {}
    for i in show(d):
        x, y = read(start ^ (1 << xs.index(i)))
        losses[i] = [sorted(a0-x), sorted(b0-y)]
    cycle = dict(exchange=show(d), single=losses, gains=[sorted(a-a0), sorted(b-b0)],
                 atoms=atoms)

    # M42 stores only missing sites. Once donors can leave, recover the full paths.
    symbols = dict(zip('uv', prior['spells']))
    g = arithmetic(xs, prior['sums'], prior['products'])
    data = (PREV/'absent.bin').read_bytes()
    paths, spells = {}, {}
    for p, q in product('uv', repeat=2):
        word = symbols[p]+symbols[q]
        alternatives = sorted(set(routes(g, word)))
        assert bool(alternatives) == bool(play(data, p+q))
        if alternatives and not live(alternatives, start):
            paths[p+q] = alternatives
            spells[p+q] = word

    must = {w: (0, ps) for w, ps in paths.items()}
    must.update({'S'+str(k): (0, sums[k]) for k in sorted(a0)})
    must.update({'P'+str(k): (1, products[k]) for k in sorted(products)})
    forbid = {'!S'+str(k): sums[k] for k in sorted(sums.keys()-a0)}

    def room(omit):
        return colour(full, start.bit_count(), [v for k, v in must.items() if k != omit],
                      [p for k, pairs in forbid.items() if k != omit for p in pairs])

    assert next(room(None), None) is None
    labels, worlds = [], {}
    for key in [*must, *forbid]:
        states = set(room(key))
        if not states:
            continue
        assert not (states & worlds.keys())
        worlds.update(dict.fromkeys(states, len(labels)))
        labels.append(key)
    data = encode(len(xs), worlds)
    (folder/'fault.bin').write_bytes(data)
    trip = visit(data)
    trip.update(exchange=[show(d) for d in trip['toggle']],
                first=show(start ^ trip['start']), tests=[labels[i] for i in trip['labels']])

    # Check just this walk directly against numeric pairs and the M42 one-bit port.
    def inspect(z):
        assert z.bit_count() == start.bit_count()
        lhs, rhs = show(z), show(full ^ z)
        sums_now = {x+y for x, y in combinations(lhs, 2)}
        products_now = {x*y % 97 for x, y in combinations(rhs, 2)}
        signal = Signal(arithmetic(lhs, prior['sums'], prior['products']))
        failed = [k for k, w in spells.items() if not signal.ask(w)]
        failed += ['S'+str(k) for k in a0-sums_now]
        failed += ['!S'+str(k) for k in sums_now-a0]
        failed += ['P'+str(k) for k in products.keys()-products_now]
        return sorted(failed)

    z = trip['start']
    for i, key in enumerate(trip['tests']):
        if i:
            z ^= trip['toggle'][i-1]
        assert inspect(z) == [key]

    # Decompose the first jump without borrowing sites outside that jump.
    start_mask, switch = trip['start'], trip['toggle'][0]
    costs = []
    for left in permutations(bits(start_mask & switch)):
        for right in permutations(bits(switch & ~start_mask)):
            z = start_mask
            stage = []
            for x, y in zip(left, right):
                z ^= x | y
                stage.append([show(x)[0], show(y)[0], inspect(z)])
            costs.append((max(len(row[2]) for row in stage), stage))
    trip['direct'] = dict(counts=Counter(v for v, _ in costs), best=min(costs)[1])
    result = dict(sites=xs, start=start, cycle=cycle, words=spells,
                  paths={w: [show(m) for m in ms] for w, ms in paths.items()},
                  old_sums=sorted(a0), old_products=sorted(b0),
                  tests=len(must)+len(forbid), labels=labels, worlds=len(worlds),
                  counts=Counter(labels[v] for v in worlds.values()), trip=trip)
    print(cycle['exchange'], cycle['gains'], len(atoms), result['tests'], result['counts'])
    print(trip['tests'], trip['first'], trip['exchange'])
    (folder/'run.json').write_text(json.dumps(result, separators=(',', ':'))+'\n')


if __name__ == '__main__':
    run(Path(sys.argv[1]))
