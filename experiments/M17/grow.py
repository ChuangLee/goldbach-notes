"""Grow a switch out of two closures, then write its output as another wire."""
import json
from pathlib import Path
import sys
from machine import buttons, collisions, graph, ignite, learn, play

HERE = Path(__file__).resolve().parent


def inputs(n):
    obj = json.loads((HERE.parent / 'M15' / f'packet{n}.json').read_text())
    # Flatten and reorder. Remove the last join, all operation IDs and masks.
    return sorted({tuple(sorted(pair)) for op in obj['ops'][:-1] for pair in op})


def fork(n):
    return json.loads((HERE.parent / 'M16' / f'fork{n}.json').read_text())


def emit(machine, words):
    for word in words:
        if word not in machine['states']:
            machine['states'][word] = play(machine, word)


def gate(n, edges, limits, target=None):
    initial = ignite(graph(n, edges), limits)
    field = initial['field']
    base = [(u, v) for u, v in edges if {field[u], field[v]} == {'+', '-'}]
    h = graph(n, base)
    a, b = buttons(h, field)
    machine = dict(n=n, limits=limits, initial=initial, core=base,
                   buttons=dict(A=a, B=b), states={})
    emit(machine, ['A', 'B', 'AB'])
    runs = machine['states']
    x, y, together = [runs[word]['field'] for word in ('A', 'B', 'AB')]
    novel = collisions(x, y, together)
    machine['native'] = novel

    def leaves(parent):
        return [v for v in h[parent] if len(h[v]) == 1 and x[v] == y[v] == '.']

    def free(i, first, second):
        return first[i] == '-' and second[i] == '.' and all(first[j] != '-' for j in h[i])

    if target is None:
        # Read a terminal that answers only the joint input, then cut the
        # bridge between its parent and the other negative front.
        target = next(p for p in novel if len(h[p]) == 1)
        u, = h[target]
        if y[u] == '-':
            x, y = y, x
        v = next(j for j in h[u] if free(j, y, x))
        c = tuple(sorted((u, v)))
        base.remove(c)
        machine['states'] = {word+'C': r for word, r in runs.items()}
        machine['mode'] = 'cut'
    else:
        # In the second graph the target is supplied as an address only.
        # Request another unlit terminal from the opposite front.
        u, = h[target]
        if y[u] == '-':
            x, y = y, x
        v = max((j for j in range(n) if free(j, y, x) and leaves(j) and j not in h[u]),
                key=lambda j: (len(h[j]), -j))
        c = tuple(sorted((u, v)))
        machine['mode'] = 'insert'
    assert free(u, x, y) and free(v, y, x)
    machine['buttons']['C'] = c
    machine['read'] = leaves(u) + leaves(v)
    emit(machine, ['', 'A', 'B', 'C', 'AB', 'AC', 'BC', 'ABC'])
    if len(machine['read']) == 2:
        machine['buttons']['D'] = tuple(machine['read'])
        emit(machine, ['D', 'AD', 'BD', 'CD', 'ABD', 'ACD', 'BCD', 'ABCD'])
    return machine


def review(machine):
    # Restore the hidden port data only after the fields have been made.
    f = fork(machine['n'])
    answer = machine['initial']['field']
    pulse = f['switch']['pulse']
    seen = [(s, t) for s, t in zip(answer, pulse) if s != '.' and t in '+-']
    mismatch = [i for i, (s, v) in enumerate(zip(answer, f['axes'][1]))
                if s != '.' and s != ('+' if v == 0 else '-')]
    return dict(pulse_matches=sum(s == t for s, t in seen), pulse_seen=len(seen),
                old_layer_exceptions=mismatch)


if __name__ == '__main__':
    out = Path(sys.argv[1])
    small = inputs(563)
    caps = learn(graph(563, small), fork(563)['switch']['pulse'])
    for n in (563, 1899):
        m = gate(n, small if n == 563 else inputs(n), caps,
                 None if n == 563 else fork(n)['pivot'])
        m['review'] = review(m)
        (out / f'gate{n}.json').write_text(json.dumps(m, separators=(',', ':')) + '\n')
        print(n, caps, m['initial']['rounds'], m['review'], m['buttons'], m['read'], flush=True)
        for w, r in m['states'].items():
            s = r['field']
            print(w or 'empty', (n-s.count('.'), ''.join(s[i] for i in m['read'])) if s else 'reject')
