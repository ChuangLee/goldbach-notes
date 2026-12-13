"""Learn at 2^14. Apart from a shared unit, apply the same program to all subsets
of three changes at 2^16. The arithmetic adapter decodes names after selection.
"""
from collections import defaultdict
from itertools import combinations
from math import isqrt, prod
from pathlib import Path
import json
import sys

import fork

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE.parent/'M48'))
import clockbag as previous

old = previous.old
SOURCE = 1 << 14
N = 1 << 16


def material(n):
    locations, rows, labels = [], defaultdict(list), {}
    for m, _, l, r in old.records(n, old.sieve(n)):
        rows[l, r].append(len(locations))
        locations.append(m)
        ds = tuple(d for d in range(1, isqrt(n)+1, 2) if m % d == 0)
        assert labels.setdefault((l, r), ds) == ds
    left, right, taps = {}, {}, {}
    board = [(left.setdefault(l, len(left)), right.setdefault(r, len(right)),
              tuple(taps.setdefault(d, len(taps)) for d in ds))
             for (l, r), ds in labels.items()]
    return board, list(rows.values()), locations, list(labels), list(taps)


def source():
    board, groups, _, cells, _ = material(SOURCE)
    root = cells.index(((), ()))
    ref = json.loads((ROOT/'x/rev/gen/R15/trf_14.json').read_text())
    missing = next(w['removed'] for w in ref['worlds'] if w['z'] == .5)
    assert len(groups[root]) == missing
    return dict(N=SOURCE, removed=missing, **fork.learn(board, root))


def directions(n):
    # M47 stores a signed displacement scaled by a common denominator.
    m46 = (old.BASE/'move.bin').read_bytes()
    scale, m47 = old.read('silent.z')
    a, _, c = previous.load(previous.HERE/'trio.bin', n)
    assert len(m46) == len(m47) == n and scale > 0
    return {'46': ([w-1 for w in m46], 1),
            '47': (m47, scale),
            '48': ([v-u for u, v in zip(a, c)], 1)}


def survey(board, groups, rule, ds):
    live, words = fork.compile_words(board, rule)
    answers = {}
    for k in range(1, len(ds)+1):
        for subset in combinations(ds, k):
            net, raw = fork.meet(groups, [ds[i] for i in subset])
            answers['+'.join(subset)] = [fork.allow(words, net), fork.allow(words, raw)]
    return live, words, answers


def check_renaming(board, groups, rule, ds, words, answers):
    # Reverse the cell order, exchange the two ports and rename every tap.
    flipped = [(-r, -l, tuple(-d for d in t)) for l, r, t in board[::-1]]
    _, new, result = survey(flipped, groups[::-1], rule, ds)
    def back(w):
        return tuple(tuple(sorted(len(board)-1-i for i in side)) for side in w)
    assert set(map(back, new)) == set(words)
    for k in answers:
        for before, after in zip(answers[k], result[k], strict=True):
            assert set(before) == set(map(back, after))


def lift(word, paths, matches, live, board, taps, locations):
    # Results are opened only now. Retain a physical unit from M47 & M48
    # for each slot, and both possible opening masks for future calls.
    slots = fork.slots(word)
    cells, counts = [], []
    for sign, i in slots:
        l, r, tags = board[i]
        choices = matches[sign, i]
        cells.append(dict(sign=sign, ports=[l, r], taps=[taps[d] for d in tags],
                          m=locations[choices[0]], locked=i not in live))
        counts.append(len(choices))
    opening = sorted(sum(1 << j for j, (_, i) in enumerate(slots) if i in first)
                     for first in paths.values())
    packet = dict(cells=cells, open=opening, choices=counts)
    assert not fork.effect(packet, 255)
    for mask in opening:
        assert mask.bit_count() == 4
        for side in [0, 1]:
            changes = defaultdict(int)
            for j, cell in enumerate(cells):
                if mask >> j & 1:
                    changes[cell['ports'][side]] += cell['sign']
            assert not any(changes.values())
        assert sum(map(abs, fork.effect(packet, mask).values())) == 1
        assert fork.dispatch(packet, mask) == [255 ^ mask]
    return packet


def reconnect(words, groups, ds, locations, answers, word):
    patch, = fork.repairs(words, groups, ds)
    chosen, name, i, j = patch
    assert chosen == word
    after = dict(ds)
    original, unit = ds[name]
    v = original.copy()
    v[i], v[j] = v[j], v[i]
    after[name] = v, unit
    for subset, (before_net, _) in answers.items():
        net, row = fork.meet(groups, [after[k] for k in subset.split('+')])
        assert fork.allow(words, net) == before_net
        assert fork.allow(words, row) == [word]
    _, joint = fork.meet(groups, list(after.values()))
    counts = [len(joint[s]) for s in fork.slots(word)]
    # Replay the original M46 checks on the patched weights as well.
    assert name == '46' and unit == 1
    least = old.sieve(N)
    shapes = old.book(N, least)
    def read(col):
        return old.check_move(N, least, shapes, old.RULE, bytes(x+1 for x in col))
    assert read(v) == read(original)
    return dict(world=name, swap=[locations[i], locations[j]], changes=[original[i], original[j]],
                joint_counts=counts, common_after=prod(counts),
                instance=[locations[joint[s][0]] for s in fork.slots(word)])


def target(rule, verify=False):
    board, groups, locations, _, taps = material(N)
    ds = directions(len(locations))
    live, words, answers = survey(board, groups, rule, ds)
    if verify:
        check_renaming(board, groups, rule, ds, words, answers)
    found = {word for views in answers.values() for view in views for word in view}
    word, = found
    _, shared = fork.meet(groups, [ds['47'], ds['48']])
    packet = lift(word, words[word], shared, live, board, taps, locations)
    patch = reconnect(words, groups, ds, locations, answers, word)
    _, other = fork.meet(groups, [ds['46'], ds['48']])
    (sign, lost), = [s for s in fork.slots(word) if s not in other]
    options, totals = {}, {}
    for name, (v, unit) in ds.items():
        options[name] = [locations[j] for j in groups[lost] if sign*v[j] >= unit]
        t = sum(v[j] for j in groups[lost])
        assert t % unit == 0
        totals[name] = t // unit
    # Compare only after selection with the erased M48 labels.
    pivot, = [c['m'] for c in packet['cells'] if c['locked']]
    peers = [[m, delta] for m, delta in zip(locations, ds['48'][0])
             if (m-pivot) % previous.P == 0]
    assert not sum(delta for _, delta in peers)
    assert set(c['m'] for c in packet['cells']).intersection(m for m, _ in peers) == {pivot}
    assert patch['instance'] == [c['m'] for c in packet['cells']]
    report = dict(N=N, rows=len(locations), cells=len(board), locked=len(board)-len(live),
                  candidates=len(words), order=['net', 'common'],
                  matches={k: list(map(len, pair)) for k, pair in answers.items()},
                  unique=len(found), common_47_48=prod(packet['choices']),
                  pending=[list(fork.effect(packet, x).items()) for x in packet['open']],
                  split=dict(direction=sign, options=options, net=totals),
                  pivot=pivot, former_peers=peers, repair=patch)
    return report, packet


def save(path, obj):
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2)+'\n')


if __name__ == '__main__':
    out = Path(sys.argv[1])
    save(out/'grammar.json', source())
    model = json.loads((out/'grammar.json').read_text())['rule']
    result, program = target(model, verify=True)
    save(out/'run.json', result)
    save(out/'switch.json', program)
    print(json.dumps(result, separators=(',', ':')))
