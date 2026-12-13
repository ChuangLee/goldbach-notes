"""Induce actions on M43 defects and transplant them into double binary shifts."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
import json
from math import isqrt
from pathlib import Path
import sys

from pulse import apply, basis, bits, echo, encode, execute, indices, translate

SOURCE = Path(__file__).resolve().parent.parent/'M43'
sys.path.insert(0, str(SOURCE))
from fault import moves


def source():
    z = json.loads((SOURCE/'run.json').read_text())
    sites = z['sites']
    worlds, edges = moves((SOURCE/'fault.bin').read_bytes())
    isolated, = set(worlds.values()) - {worlds[x] for x in edges}
    src = [x for x, label in worlds.items() if label == isolated]
    links = [(x, y) for x in src for y in worlds if worlds[y] != isolated
             and (x ^ y).bit_count() == 6]
    left, right = (sorted({edge[i] for edge in links}) for i in (0, 1))
    tests = defaultdict(list)
    for i, j in combinations(range(len(sites)), 2):
        a, b = sites[i], sites[j]
        mask = (1 << i) | (1 << j)
        tests[('S' if a+b in z['old_sums'] else '!S')+str(a+b)].append(mask)
        tests['P'+str(a*b % 97)].append(mask)
    for key in z['labels']:
        tests.pop(key, None)

    @lru_cache(None)
    def hear(x):
        return tuple(k for k, paths in tests.items()
                     if any(m & (~x if k.startswith('P') else x) == m
                            for m in paths) == k.startswith('!'))

    assert not any(hear(x) for x in left+right)
    ops, stats = echo(left, right, hear)
    names, code, gates = basis(ops)
    active = [left[w.bit_length()-1] for w in code]
    stats.update(interfaces=[left, right], signals=names, code=code,
                 active=active, actions=[[i, j, g] for (i, j), g in ops.items()],
                 changes=[[sites[k] for k in indices(a ^ b)]
                          for a, b in combinations(active, 2)])
    return encode(code, gates), stats


def triples(n):
    def lane(parity):
        return [sum(1 << i for i in triple)
                for triple in combinations(range(parity, 2*n, 2), 3)]
    sums = {}
    for triple in combinations(range(2*n), 3):
        h = sum(1 << i for i in triple)
        sums[h] = [(2 << a)+(2 << b)
                   for a, b in combinations_with_replacement(triple, 2)]
    return lane(0), lane(1), sums


def material(n, limit=4096):
    left, right, shifts = triples(n)
    primes = {p for p in range(3, limit, 2)
              if all(p % i for i in range(2, isqrt(p)+1))}
    cover = {h: {p+d for d in ds for p in primes if p+d < limit}
             for h, ds in shifts.items()}
    common = set.intersection(*(cover[h] for h in left+right))
    # Keep one name for each distinct failure pattern, before looking at pulses.
    patterns = {}
    for m in sorted(common):
        bad = tuple(h for h in shifts if m not in cover[h])
        if bad:
            patterns.setdefault(bad, m)
    hidden = defaultdict(list)
    for bad, m in patterns.items():
        for h in bad:
            hidden[h].append(m)
    ops, stats = echo(left, right, hidden.__getitem__)
    encodings = translate(ops)
    stats.update(common=len(common), patterns=len(patterns), encodings=len(encodings),
                 disjoint=sum(not (a & b or a & c or b & c) for _, _, (a, b, c), _ in encodings))
    return stats, encodings, (left, right, shifts, primes)


def edit(names, gates, medium):
    left, right, shifts, primes = medium
    hub, a, b = names
    base = {m: {h: {m-d for d in ds if m-d in primes} for h, ds in shifts.items()}
            for m in names}
    # Add a single previously absent odd position. Forbid changing even one
    # endpoint witness. Intermediate witnesses are free to change.
    gain = defaultdict(list)
    blocked = set()
    for m in names:
        for h, ds in shifts.items():
            for d in ds:
                x = m-d
                if x < 3 or x in primes:
                    continue
                if h in left or h in right:
                    blocked.add(x)
                elif not base[m][h]:
                    gain[x].append((m, h))

    zero = (0,)*len(left)

    def read(extra):
        pool = primes | set(extra)
        failed = defaultdict(list)
        for m in names:
            for h, ds in shifts.items():
                ways = {m-d for d in ds if m-d in pool}
                if h in left or h in right:
                    assert ways and ways == base[m][h]
                if not ways:
                    failed[h].append(m)
        ops, _ = echo(left, right, failed.__getitem__)
        return tuple(ops.get(tuple(sorted((hub, target))), zero) for target in (a, b))

    assert read(()) == gates
    off = [[], []]
    for x in sorted(gain.keys()-blocked, key=lambda x: (len(gain[x]), x)):
        actual = read([x])
        for i in (0, 1):
            if actual[i] == zero and actual[1-i] == gates[1-i]:
                off[i].append(x)
    for x, y in product(*off):
        if read([x, y]) == (zero, zero):
            return dict(sites=[x, y], changes=[gain[x], gain[y]],
                        keys=[[], [x], [y], [x, y]],
                        actions=[read(s) for s in ([], [x], [y], [x, y])])
    raise ValueError('no independent switch pair for the first transfer')


def run(folder):
    old, original = source()
    smaller = material(4)[0]
    stats, options, medium = material(5)
    _, names, code, gates = options[0]
    new = encode(code, gates)
    # Exercise all eight input sums without exposing any endpoint names.
    for letter in 'XY':
        for v in range(8):
            assert execute(old, letter, v) == execute(new, letter, v)
    left, right = medium[:2]
    stats.update(left=left, right=right, signals=names, code=code,
                 gates=gates, switches=edit(names, gates, medium))
    for name, data in [('source', old), ('shift', new)]:
        (folder/(name+'.bin')).write_bytes(data)
    for i, changed in enumerate(stats['switches']['actions'][1:], 1):
        (folder/f'off{i}.bin').write_bytes(encode(code, changed))
    result = dict(source=original, small=smaller, shift=stats)
    (folder/'pulse.json').write_text(json.dumps(result, separators=(',', ':'))+'\n')
    print(original['signals'], original['code'], original['changes'])
    print(smaller)
    print(names, code, stats['encodings'], stats['disjoint'], stats['switches']['sites'])


if __name__ == '__main__':
    run(Path(sys.argv[1]))
