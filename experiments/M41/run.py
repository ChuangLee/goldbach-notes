"""Generate three arithmetic alphabets and two controls without a designated path."""
from itertools import combinations
import json
from math import prod
from pathlib import Path
import sys

from spawn import choices, close, core, erase, factors, lift, mix, read, select, sinks, spawn, surplus

HERE = Path(__file__).resolve().parent
RULE = json.loads((HERE.parent/'M40/return.json').read_text())['common']


def machine(folder, name, policy):
    g = mix(policy)
    assert all(len(v) > 1 and set(v) <= g.keys() for v in g.values())
    assert list(sinks(g)) == [sorted(g)]
    keys, data = erase(g)
    (folder/(name+'.bin')).write_bytes(data)
    table = read(data)
    assert all(sorted(keys[t] for t in word) == list(g[r]) for r, word in zip(keys, table))
    centers = sorted(set(policy.values()))
    singles = [(n, len(core(choices([n])))) for n in centers]
    return dict(machine=name+'.bin', keys=keys, centers=[policy[r] for r in keys],
                expansion=table, lift=lift(g, RULE), single=singles,
                pooled=len(core(choices(centers))))


def reverse(folder, packet):
    family = close(packet)
    policy = {r: n for n, w, rs in family for r in rs}
    for n, w, rs in family:
        assert prod(n-r for r in rs) == packet*prod(rs)
    result = machine(folder, str(packet), policy)
    result.update(packet=packet, all_returns=list(spawn(packet)), cover=family)
    return result


def adjacent(folder, distinct):
    # No input packets, specified paths or required cycle lengths.
    for n in range(8, 100, 2):
        centers = [n, n+2]
        if any(core(choices([m])) for m in centers):
            continue
        policy = next(select(core(choices(centers)), distinct), None)
        if policy:
            return machine(folder, 'distinct' if distinct else 'free', policy)
    raise ValueError('no survivor')


def real(n):
    # Center values from Bożek, arXiv:1909.09900, Table 1. Keep every prime exit.
    h = core(choices([n]))
    graph = {r: opts[n] for r, opts in h.items()}
    c, = sinks(graph)
    g = {r: graph[r] for r in c}
    big = prod(n-r for r in c)
    assert set(x for word in g.values() for x in word) == set(c)
    return dict(n=n, basin=len(h), c=c, rows=list(g.values()), product=str(big),
                lift=lift(g, RULE))


def exchange(folder, case):
    """Keep one bytecode and two marginal inventories. Rewire only the dictionary."""
    words = read((folder/case['machine']).read_bytes())
    keys = case['keys']
    def outputs(p):
        return [prod(p[j] for j in word) for word in words]

    old = outputs(keys)
    private = [i for i in range(len(words)) if sum(w.count(i) for w in words) == 1]
    for i, j in combinations(private, 2):
        alt = keys.copy()
        alt[i], alt[j] = alt[j], alt[i]
        new = outputs(alt)
        centers = [r+q for r, q in zip(alt, new)]
        if sorted(new) != sorted(old) or len(set(centers)) == 1:
            continue
        assert all(n % r for n, r in zip(centers, alt))
        cycles = [[keys.index(r) for r in rs] for _, _, rs in case['cover']]
        for cycle in cycles:
            assert prod(new[t] for t in cycle) == case['packet']*prod(alt[t] for t in cycle)
        return dict(machine=case['machine'], private=private, swap=[i, j],
                    keys=[keys, alt], outputs=[old, new], centers=[case['centers'], centers],
                    cycles=cycles)
    raise ValueError('no exchange')


def run(folder):
    real_cases = [real(n) for n in (128, 1718, 1862, 1928, 2200, 6142)]
    small = real_cases[0]
    pair = next(surplus(dict(zip(small['c'], small['rows']))))
    results = dict(rule=RULE, real=real_cases, emission=pair,
                   packets=[reverse(folder, p) for p in (prod(pair[2]), 189, 945)],
                   adjacent=[adjacent(folder, flag) for flag in (False, True)])
    results['exchange'] = exchange(folder, results['packets'][0])
    print(results['exchange'])
    (folder/'worlds.json').write_text(json.dumps(results, separators=(',', ':'))+'\n')
    for a in real_cases:
        print(a['n'], a['basin'], len(a['c']), a['lift'])
    for m in results['packets'] + results['adjacent']:
        print(m['machine'], list(zip(m['keys'], m['centers'])), m['lift'],
              m['single'], m['pooled'])


if __name__ == '__main__':
    run(Path(sys.argv[1]))
