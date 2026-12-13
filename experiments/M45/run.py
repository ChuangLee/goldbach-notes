"""Grow two interacting materials, then look for a joint action invisible in series."""
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, product
import json
from math import gcd, isqrt
from pathlib import Path
import sys

from duet import Material, advance, difference, sums


def powers(t):
    return {(2**i)+(2**j) for i, j in combinations_with_replacement(t, 2)}


def mixed(t):
    return {a*a+b**3 for a, b in product([2*i-1 for i in t], repeat=2)
            if gcd(a, b) == 1}


def compile_material(rule, limit=8192):
    primes = {p for p in range(3, limit, 2)
              if all(p % i for i in range(3, isqrt(p)+1, 2))}
    shifts = {t: rule(t) for t in combinations(range(1, 11), 3)}
    stable = [t for t in shifts if len({i % 2 for i in t}) == 1]
    fixed = set.union(*(shifts[t] for t in stable))
    covered = set.intersection(*({p+d for d in shifts[t] for p in primes if p+d < limit}
                                 for t in stable))
    misses = [(m, t) for m in sorted(covered) for t, ds in shifts.items()
              if not any(m-d in primes for d in ds)]
    targets = sorted({m for m, _ in misses})
    blocked = {m-d for m in targets for d in fixed}
    origins = defaultdict(list)
    for m, t in misses:
        row = frozenset(m-d for d in shifts[t] if m-d >= 3 and m-d not in blocked)
        if row:
            origins[row].append([m, t])
    sites = frozenset().union(*origins)
    assert sites.isdisjoint(primes | blocked)
    # Keep all writable sites. Equal requests cancel in pairs, even across targets.
    g = Material(sites, [r for r, src in origins.items() if len(src) % 2])
    stats = dict(targets=targets, stable=len(stable), missing=len(misses),
                 writable=sum(map(len, origins.values())), sites=len(sites),
                 gates=len(g.gates))
    return g, origins, stats


def mirrored(g):
    # Fixed emissions with two common endpoints and a reflected interior point.
    ones = sorted(next(iter(e)) for e in g.gates if len(e) == 1)
    choices = set(ones)
    starts = {}
    for a, b, c in combinations(ones, 3):
        d = b+c-a
        shape = (b-a, c-a)
        if d not in choices or shape in starts:
            continue
        if all(g.emit(t) == t for t in ({a, b, d}, {a, c, d})):
            starts[shape] = a
    return starts


def serial(pair, seeds, letters):
    # Close the paired graph under both singletons. Observe integer counts.
    graph = []
    pending = [seeds]
    ids = {seeds: 0}
    for states in pending:
        left, right = map(sums, states)
        if left != right:
            return None
        edges = []
        for n in letters:
            nxt = tuple(advance(pair, z, [n]) for z in states)
            if nxt not in ids:
                ids[nxt] = len(pending)
                pending.append(nxt)
            edges.append(ids[nxt])
        graph.append(dict(states=[list(map(sorted, z)) for z in states],
                          read=sorted(left.items()), next=edges))
    return graph


def discover(pair):
    a, b = map(mirrored, pair)
    for i, j in sorted(a.keys() & b.keys()):
        x, y = a[i, j], b[i, j]
        seeds = tuple((frozenset((x, x+k, x+i+j)), frozenset((y, y+i+j-k, y+i+j)))
                      for k in (j, i))
        assert sums(seeds[0]) == sums(seeds[1])
        for letters in combinations(sorted(sums(seeds[0])), 2):
            outputs = [sums(advance(pair, z, letters)) for z in seeds]
            if outputs[0] == outputs[1]:
                continue
            graph = serial(pair, seeds, letters)
            if graph:
                return seeds, letters, graph, [sorted(r.items()) for r in outputs]
    raise ValueError('no separating packet')


def detectors(pair, sites):
    # For each shifted packet, collect the two cross terms per binary row.
    # x*x and x coincide on a bit. Each output stores a set of monomials.
    left, right = pair
    assert all(len(row) <= 2 for row in left.gates)
    nearby = [tuple(sorted(r)) for r in left.gates
              if len(r) == 2 and not r.isdisjoint(sites)]
    for y in sorted(right.sites):
        poly = {s: Counter() for s in sites}
        for x, z in nearby:
            for i, j in (sites, sites[::-1]):
                term = frozenset([y+i-x, y+j-z])
                if term <= right.sites:
                    for s in sites:
                        if s == x or s == z:
                            poly[s][term] += 1
        if all({t for t, c in p.items() if c % 2} == {frozenset([y])}
               for p in poly.values()):
            yield y


def run(folder):
    a, src, sa = compile_material(powers)
    b, _, sb = compile_material(mixed)
    pair = a, b
    # From the unmodified prime substrates, let each joint output write the next state.
    raw = [tuple(g.emit(g.sites) for g in pair)]
    for _ in range(3):
        raw.append(advance(pair, raw[-1]))
    seeds, letters, graph, outputs = discover(pair)
    defects = [[sorted(difference(g, other, *letters))
                for g, other in zip(pair, reversed(z))] for z in seeds]
    site_pair, = [r for d in defects for r in d if r]
    row = frozenset(site_pair)
    assert len(row) == 2 and row in a.gates
    cut = Material(a.sites, [r for r in a.gates if r != row]), b
    assert serial(cut, seeds, letters) == graph
    ablated = [sums(advance(cut, z, letters)) for z in seeds]
    assert ablated[0] == ablated[1]

    readers = list(detectors(pair, site_pair))
    active = set().union(*b.gates)
    logs = []
    for x, y in raw:
        taps = [n for n in readers if n in y]
        for n in readers:
            pulse = difference(a, y, n+site_pair[0], n+site_pair[1])
            assert pulse & row == (row if n in y else set())
        logs.append(dict(left=sorted(x), right=sorted(y), read=taps))
    machine = dict(pair=[g.export() for g in pair], letters=letters,
                   seeds=[list(map(sorted, z)) for z in seeds],
                   offsets=site_pair, readers=readers)
    result = dict(materials=[sa, sb], raw=logs, serial=graph, packet=outputs,
                  defect=defects, source=src[row], cut=sorted(ablated[0].items()),
                  active_readers=sorted(active.intersection(readers)))
    for name, obj in [('duet', machine), ('run', result)]:
        (folder/(name+'.json')).write_text(json.dumps(obj, separators=(',', ':'))+'\n')
    print(letters, len(graph), outputs, defects, src[row])
    print(len(readers), len(result['active_readers']),
          [(len(t['left']), len(t['right']), len(t['read'])) for t in logs])


if __name__ == '__main__':
    run(Path(sys.argv[1]))
