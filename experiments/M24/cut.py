"""Take out the M23 return before fusion. Use only two-letter instructions to cross the cut."""
from collections import defaultdict
from pathlib import Path
import sys

from action import cells, clock, fold, fuse, get, load, orbit, save, tick

N = 1899
path = get(f'M23/path{N}.json')
target = next(row['target'] for row in get('M23/readout.json') if row['n'] == N)
edits = path['edits'] + target['extra']
hole, = target['return'][0]['ports'][1]
ids = [i for i in range(N+1+len(edits)) if i != hole]
pos = {x: i for i, x in enumerate(ids)}


def prepare(dest):
    ops = [[[pos[x] for x in pair] for pair in op] for op in edits if op[0][0] != hole]
    add = get(f'M22/edit{N}.json')['add']
    fuse(dest, N, 'cut', len(ids), [[row]+ops for row in add])


def race(planes):
    raw = cells(planes)
    p, u = map(pos.get, path['root'])
    h = list(map(pos.get, target['root']))
    seed = tuple(int(q.d[u, p]) for q in planes)
    start = fold(planes, seed)
    assert start == fold(planes, tuple(q.d[tuple(h)] for q in planes))

    def shoot(wires):
        time = clock(set(raw) | wires, start)
        contacts = defaultdict(set)
        for observer in h:
            for i in range(N):
                if i in h:
                    continue
                edge = fold(planes, tuple(q.d[observer, i] for q in planes))
                k = tick(time, edge)
                if k >= 0:
                    contacts[k].add(i)
        pairs = [[k, *sorted(row)] for k, row in sorted(contacts.items()) if len(row) == 2]
        assert all(len(row) <= 2 for row in contacts.values())
        # Count old pairs once, irrespective of how many instructions can see them.
        reached = sum(m for (i, _), m in raw.items() if i in time)
        end = max(tick(time, e) for e in set(raw) | wires)
        return dict(last=end, reached=reached, wires=len(wires), novel=len(wires-set(raw)), hits=pairs)

    bare = shoot(set())
    _, a, b = bare['hits'][0]
    probes = []
    for i, j in [(a, b), (b, a)]:
        move = [planes[0].op(a, b), planes[1].op(i, j)]
        w = tuple(t[x] for t, x in zip(move, seed))
        assert min(w) >= 0
        edge = fold(planes, w)
        probes.append(dict(orders=[[a, b], [i, j]], edge=edge, **shoot({edge})))

    def reenter(record):
        steps = [(x, y) for _, x, y in record['hits']]
        return shoot(orbit(planes, seed, steps))

    once = reenter(bare)
    twice = reenter(once)
    return dict(omit=hole, size=len(ids), root=target['root'], seed=seed, start=start,
                bare=bare, probes=probes, once=once, twice=twice)


def emit(dest, planes):
    data = race(planes)
    save(dest/'relay.json', data)
    for test in [data['bare'], *data['probes'], data['once'], data['twice']]:
        print(test['last'], test['reached'], test['wires'], len(test['hits']), flush=True)


if __name__ == '__main__':
    out = Path(sys.argv[1])
    prepare(out)
    emit(out, load(out, 'cut'))
