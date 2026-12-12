"""Compile the inferred local rule into a disjoint alphabet of prime pairs."""
from pathlib import Path
import json
import sys
from itertools import combinations
from host import Host, hear

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'M26'))
from echo import (combine, eliminate, frames, label, odd, pairs_for, parity,
                  read, reduce_word, save, windows)

BOOKS = json.loads((HERE.parent/'M26/echo.json').read_text())['books']
W = len(windows)-1
C = 1 << W
FULL = C-1
ONES = 2*C-1
UNIT = [1 << i for i in range(W+1)]


def inverse(rows):
    base, lost = eliminate([read(v, rows) for v in UNIT])
    assert len(rows) == len(base) == W+1 and not lost
    return [reduce_word(base, v)[1] for v in UNIT]


def frame():
    # Use the two M26 possible windows, before any pair book selects one.
    turn = [odd(w) for w in windows]
    impulse = [ONES ^ 1]
    for _ in range(W-1):
        impulse.append(combine(impulse[-1], turn))
    _, delayed = eliminate([read(v, impulse[:-1]) for v in UNIT])
    rows = [next(v for v in delayed if parity(v & impulse[-1]))]
    for _ in range(W-1):
        rows.append(read(rows[-1], turn))
    assert read(impulse[0], rows) == C//2
    return rows, inverse(rows+[ONES])


def lift(wire, back):
    options = []
    for book in BOOKS:
        rows = [read(int(r, 16), back) for r in book['rows']]
        base, _ = eliminate(rows)
        error, key = reduce_word(base, wire)
        if not error:
            options.append((key.bit_count(), book['target'], key, rows))
    _, target, key, rows = min(options)
    # A pulse can use any selected contact live at both poles.
    choices = {i: r for i, r in enumerate(rows)
               if key >> i & 1 and parity(r & C) and parity(r & ONES)}
    watch = [r for r in rows if r not in (0, C)]
    meta = dict(book=target, key=hex(key), costs=[list(p[:2]) for p in options])
    return watch, choices, meta


def transplant(back):
    banned = {i for b in BOOKS for pair in b['pairs'] for i in pair}

    def port(i):
        word = sum(((w[1] >> i) & 1) << j for j, w in enumerate(frames))
        return read(word, back)

    trials = []
    start = max(b['target'] for b in BOOKS)
    for e in range(1, start.bit_length()):
        n = start-(1 << e)
        pairs, rows = [], []
        for i, j in pairs_for(1, n):
            if i in banned or j in banned:
                continue
            a, b = port(i), port(j)
            if a != b and C not in (a, b):
                continue
            rows.append(b if a == C else a)
            pairs.append([i, j])
        rank = len(eliminate(rows)[0])
        trials.append([n, len(rows), rank])
        if rank < W+1:
            continue
        basis = []
        for i, row in enumerate(rows):
            if not eliminate([rows[j] for j in basis]+[row])[1]:
                basis.append(i)
        return trials, [pairs[j] for j in basis], [rows[j] for j in basis]
    raise ValueError('no disjoint dictionary')


def fold_rule(rule):
    # Lower a forward sweep to a shift and a list of conditional toggles.
    if rule['order'] != sorted(rule['order']):
        raise ValueError('visits require a different sweep')
    taps = int(rule['wire'], 16)
    wire = 0
    for j in range(1, W):
        bit = (taps >> j) & 1
        states = [(rule['law'] >> (2*a+bit)) & 1 for a in (0, 1)]
        if states[0] != bit or states[0] == states[1]:
            raise ValueError('nonlinear accumulator')
        wire |= states[0] << j
    # In the opposite bank, read the complement and complement the result.
    output = []
    for mode in (0, 1):
        for low in (0, 1):
            for value in (0, 1):
                heard = value ^ (mode & parity(wire))
                output.append(mode ^ ((mode ^ low) & heard))
    return wire, output


def compile_rule(rule):
    wire, output = fold_rule(rule)
    coord, back = frame()
    watch, choices, origin = lift(wire, back)
    trials, pairs, rows = transplant(back)
    inverse_rows = inverse(rows)

    def emit(row):
        return hex(read(row, inverse_rows))

    # Each output is a parity on live pairs. One selected bit then toggles
    # precisely the outputs that see the newly inserted coordinate.
    shift = [emit(((r << 1) & FULL) | (r & C)) for r in rows]
    forward = [read(v, coord+[ONES]) for v in UNIT]
    circuit = dict(target=trials[-1][0], trials=trials, source=origin, addresses=pairs,
                   primes=[[label(i), label(j)] for i, j in pairs],
                   encode=[hex(read(r, forward)) for r in rows],
                   shift=shift, insert=hex(read(C//2, rows)), low=emit(1), gate=emit(wire),
                   output=output, watch=list(map(emit, watch)))
    return circuit, {i: emit(v) for i, v in choices.items()}, watch, rows


def signature(machine, value):
    state = (value, 1)
    seen = {}
    while state not in seen:
        seen[state] = len(seen)
        state = machine.step(*state)
    return len(seen)-seen[state]


def distinguish(circuit, choices, watch, rows):
    # If dark bit 0 is clear, a preview just shifts. Choose the null
    # directions of the change, so the circuit must consult its pulse.
    forms = [1]+[r ^ (r << 1) for r in watch]
    _, silent = eliminate([read(v, forms) for v in UNIT[:-1]])
    candidates = [Host(dict(circuit, pulse=p)) for p in choices.values()]
    blank = [signature(m, hear(ONES, rows)) for m in candidates]
    tests = []
    size = len(candidates)

    def separate(tests):
        return len(set(zip(*(t['votes'] for t in tests)))) == size

    for dark in silent:
        value = hear(ONES ^ dark, rows)
        votes = [int(signature(m, value) != p) for m, p in zip(candidates, blank)]
        if len(set(votes)) > 1:
            tests.append(dict(dark=hex(dark), votes=votes))
        if separate(tests):
            break
    selected = next(s for n in range(1, len(tests)+1)
                    for s in combinations(tests, n) if separate(s))
    return dict(indices=list(choices), blank=blank, tests=selected)


if __name__ == '__main__':
    dest = Path(sys.argv[1])
    data, choices, watch, rows = compile_rule(json.loads((dest/'rule.json').read_text()))
    if len(sys.argv) == 2:
        save(dest/'latent.json', distinguish(data, choices, watch, rows))
    else:
        tests = json.loads((dest/'latent.json').read_text())
        replies = json.loads((dest/'echoes.json').read_text())
        i, = [i for j, i in enumerate(tests['indices'])
              if [t['votes'][j] for t in tests['tests']] == replies]
        data['source']['pulse'] = i
        data['pulse'] = choices[i]
        save(dest/'graft.json', data)
        print('host', data['trials'], data['source'])
