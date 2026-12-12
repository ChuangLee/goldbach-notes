"""A partial word on the five inputs. A dot skips a site."""
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'M18'))
from dual import graph, ignite, dualize, pack, bare
from machine import wave
from loop import TRIPLES
from read import variables, ways
from itertools import combinations


def frame(machine, edges, word):
    if word == 'AB':
        return bare(edges)
    buttons = [machine['buttons'][key] for key in word]
    g = graph(machine['n'], edges + buttons)
    return buttons, g, ignite(g, machine['limits'])['field']


def stimuli(machine, g, f, word):
    if len(word) != len(machine['inputs']) or not set(word) <= set('.+-'):
        raise ValueError('expected five symbols from .+-')
    n = len(g)
    seeds = [(i, s) for i, s in enumerate(f) if s != '.']
    start = wave(g, machine['limits'], (['.']*n, [0]*n, [0]*n), seeds)
    pins = [(i, s) for i, s in zip(machine['inputs'], word) if s != '.']
    out = wave(g, machine['limits'], start, pins)
    early = ''.join(out[0]) if out else None
    return early, ignite(g, machine['limits'], pins)['field']


def projections(clauses):
    def profile(rules):
        terms = tuple(sorted(rules))
        ids = sorted(variables(terms))
        pairs = [ways(tuple(sorted(terms + ((a ^ 1,), (b ^ 1,)))))
                 for i, j in combinations(ids, 2)
                 for a in (2*i, 2*i+1) for b in (2*j, 2*j+1)]
        return ids, ways(terms), pairs
    (ids, total, x), (other, count, y) = map(profile, clauses)
    assert ids == other and total == count
    assert list(map(bool, x)) == list(map(bool, y))
    return dict(active=ids, total=total, possible=sum(map(bool, x)),
                pairs=len(x), different_counts=sum(a != b for a, b in zip(x, y)))


def scan(machine, words, grow=False):
    edges = [machine['core']+extra for extra in machine['switches']]
    degrees = [list(map(len, graph(machine['n'], e))) for e in edges]
    assert degrees[0] == degrees[1]
    report = {}
    for word in (['AB']+TRIPLES if grow else ['ACD']):
        frames = [frame(machine, e, word) for e in edges]
        assert frames[0][2] == frames[1][2]
        if word == 'ACD':
            active = frames
        if not grow:
            continue
        tables = [dualize(g, f) for _, g, f in frames]
        assert tables[0] == tables[1]
        programs = [pack(*fr, *tab) for fr, tab in zip(frames, tables)]
        clauses = [set(p.pop('forbid')) for p in programs]
        assert programs[0] == programs[1]
        diff = [sorted(clauses[k] - clauses[1-k]) for k in (0, 1)]
        report[word] = dict(blank=frames[0][2].count('.'), variables=programs[0]['size'],
                            history=tables[0][1], unique=diff)
        if word == 'ACD':
            assert all(len(d)==1 and len(d[0])==3 for d in diff)
            report[word].update(common=sorted(clauses[0] & clauses[1]),
                                inputs=[programs[0]['ports'][i] for i in machine['inputs']],
                                projection=projections(clauses))
        else:
            assert diff == [[], []]
        if word == 'AB':
            old = json.loads((HERE.parent/'M18'/'loom.json').read_text())
            ordered = sorted(clauses[0], key=lambda t: (len(t), t))
            ab = json.loads(json.dumps(dict(programs[0], forbid=ordered)))
            report[word]['source_history'] = old.pop('history')
            ab.pop('history')
            assert old == ab

    result, transient = {}, {}
    if grow:
        view = report['ACD']
        x, y = [set(side[0]) for side in view['unique']]
        for pins in (x & y, x, y):
            words.append(''.join('+' if i in pins else '-' if i ^ 1 in pins else '.'
                                 for i in view['inputs']))
    for word in words:
        early, fields = zip(*(stimuli(machine, g, f, word) for _, g, f in active))
        if word.count('.') == 4:
            if early[0] != early[1]:
                transient[word] = [i for i, (a,b) in enumerate(zip(*early)) if a != b]
            assert fields[0] == fields[1]
        result[word] = [None if s is None else
                        ''.join(s[i] for i in machine['inputs'] + machine['copies'])
                        for s in fields]
    return dict(views=report, transient=transient, pulses=result)


if __name__ == '__main__':
    obj = json.loads(Path(sys.argv[1]).read_text())
    grow = sys.argv[2:] == ['grow']
    singles = ['.'*i+c+'.'*(4-i) for i in range(5) for c in '+-']
    words = singles if grow else sys.argv[2:]
    print(json.dumps(scan(obj, words, grow), separators=(',', ':')))
