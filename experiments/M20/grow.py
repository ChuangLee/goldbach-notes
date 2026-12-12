"""Measure the two windows once. Let echo.py write graphs, then play them back."""
from hashlib import sha256
import json
from pathlib import Path
import sys

from echo import both, fold, orbit

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'M19'))
from probe import frame
from dual import spread, dualize, pack, ignite


def immediate(g, field, s):
    # One synchronous tick of M17, including saturation against fixed minuses.
    i, negative = divmod(s, 2)
    if not negative:
        return {s} | {2*j+1 for j in g[i] if field[j] == '.'}
    plus = set()
    for j in g[i]:
        if field[j] == '-':
            plus.update(k for k in g[i]+g[j] if field[k] == '.' and k != i)
        if field[j] == '.' and any(field[k] == '-' for k in g[j]):
            plus.add(j)
    return {s} | {2*j for j in plus}


def sample(machine, edges):
    buttons, g, field = frame(machine, edges, 'ACD')
    live = [2*i+k for i, c in enumerate(field) if c == '.' for k in (0, 1)]
    mask = sum(1 << s for s in live)
    raw = [1 << (2*i+k) if c == '.' else mask if c == sign else 0
           for i, c in enumerate(field) for k, sign in enumerate('+-')]
    spread(raw, g)
    closed, history = dualize(g, field)
    # Shuffle the two directions independently. The key stays with the reader.
    key = sorted(live, key=lambda t: sha256(str(t).encode()).digest())
    tape = dict(M=[], H=[])
    for s in key:
        direct = immediate(g, field, s)
        first = {t for t in live if raw[t] >> s & 1}
        end = {t for t in live if closed[t] >> s & 1}
        assert direct <= first <= end
        for k, delta in (('M', first-direct), ('H', end-first)):
            tape[k].append([i for i, t in enumerate(key) if t in delta])
    return tape, key, (buttons, g, field, closed, history), raw


def norm(edges):
    return {tuple(sorted(e)) for e in edges}


def contacts(key, seed, state):
    peer = both(seed['peer'])
    return norm((key[peer[s]]//2, key[t]//2) for s, t in state)


def crosscheck(seed, step, key, reading, limits):
    # Decode the opposite only after the anonymous machine has finished.
    s, stop = seed['mark'], seed['stop']
    pulse = [key[s] ^ 1, key[stop]]
    pins = [(u//2, '+-'[u & 1]) for u in pulse]
    out = ignite(reading[1], limits, pins)['field']
    screen = ''.join(out[key[t]//2] for pair in seed['back'] for t in pair)
    p = pack(*reading)
    terms = pulse + [key[dict(step['state'])[s]]]
    code = sorted(p['ports'][t//2] ^ (t & 1) for t in terms)
    assert [code] == [list(term) for term in p['forbid'] if len(term) == 3]
    return code, screen


def grow(dest):
    def save(name, data):
        (dest / (name+'.json')).write_text(json.dumps(data, separators=(',', ':'))+'\n')

    m = json.loads((HERE.parent / 'M19' / 'twins.json').read_text())
    base = norm(m['core'] + m['switches'][0])
    sample0 = sample(m, sorted(base))
    tape, key, reference, _ = sample0
    seed = fold(tape)
    run = orbit(seed)
    save('tape', tape)
    save('seed', seed)
    save('orbit', run)
    # Only now compare with the second twin and read the ternary clauses.
    twin = norm(m['core'] + m['switches'][1])
    old = contacts(key, seed, seed['state'])
    assert old <= base
    rows, firsts = [], []
    for i, step in enumerate(run['steps']):
        wires = contacts(key, seed, step['state'])
        edges = (base - old) | wires
        other, ids, reading, raw = sample(m, sorted(edges)) if i else sample0
        assert key == ids and reference[2:] == reading[2:]
        assert fold(other) == dict(seed, state=[list(x) for x in step['state']])
        if raw not in firsts:
            firsts.append(raw)
        code, screen = crosscheck(seed, step, key, reading, m['limits'])
        rows.append(dict(word=step['word'], wires=sorted(wires), first=firsts.index(raw),
                         triple=code, screen=screen, twin=edges == twin,
                         changes={k: sum(a != b for a, b in zip(tape[k], other[k]))
                                  for k in tape}))
    save('readout', dict(key=key, replace=sorted(old), steps=rows))
    print(' '.join(r['word'] for r in rows), '->', run['repeat'])
    print('twin', [i for i, r in enumerate(rows) if r['twin']])
    print('raw tables', len(firsts), 'triples', sorted({tuple(r['triple']) for r in rows}))


if __name__ == '__main__':
    grow(Path(sys.argv[1]))
