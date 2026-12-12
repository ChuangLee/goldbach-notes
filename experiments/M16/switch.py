"""Execute the two competing alphabets from the saved axes alone."""
import json
from pathlib import Path
import sys

import numpy as np


def bands(values, weights):
    # Maximal consecutive run with greatest total ordered mass.
    order = np.argsort(values)
    seq = values[order]
    starts = np.r_[0, np.flatnonzero(np.diff(seq) != 1)+1]
    ends = np.r_[starts[1:]-1, len(seq)-1]
    mass = np.add.reduceat(weights[order], starts)
    j = mass.argmax()
    return int(mass[j]), int(seq[starts[j]]), int(seq[ends[j]])


def project(machine, world):
    x, v = np.asarray(machine['axes'])
    return len(machine['layers'])*x + world['t']*v


def read(machine, masks, port=None):
    out = []
    for world in machine['worlds']:
        y = project(machine, world)
        lo = y.min()
        count = np.bincount(np.add.outer(y-lo, y-lo).ravel())
        spans = []
        for j, m in enumerate(masks):
            z = y[m + ([port] if j == 0 and port is not None else [])] - lo
            dark = (count > 0) & (np.bincount(np.add.outer(z, z).ravel(), minlength=len(count)) == 0)
            _, a, b = bands(np.flatnonzero(dark), count[dark])
            spans.append([int(a+2*lo), int(b+2*lo)])
        common = set.intersection(*map(set, spans))
        out.append(dict(bands=spans, lengths=[b-a+1 for a, b in spans],
                        endpoint=common.pop() if len(common) == 1 else None))
    return out


def feedback(machine, masks):
    # Pull the first band's cells back to the ports that could light each one.
    # Each column gives the first hit of one extra bit, measured from the joint end.
    assert len(machine['worlds']) == 2
    m = masks[0]
    lanes = []
    for world in machine['worlds']:
        y = project(machine, world)
        a, b = world['bands'][0]
        e = world['endpoint']
        cells = np.arange(a, b+1)
        if e == b:
            cells = cells[::-1]
        hits = np.isin(cells[:, None]-y, y[m]) | (cells[:, None] == 2*y)
        lanes.append(np.vstack([hits, np.ones(len(y), bool)]).argmax(0))
    # Feed each alphabet one of its own output ports. Match the unordered
    # lengths across edits, hiding which lane won until both bits are chosen.
    choices, votes = [], []
    direction = np.sign(lanes[0]-lanes[1])
    symbols = np.array(['-', '0', '+'])[direction+1]
    symbols[m] = '.'

    def tally(ports):
        # Lane 0 longer, lane 1 longer, tie. Only measure the original prefix.
        return [int(np.count_nonzero(direction[ports] == s)) for s in (1, -1, 0)]

    used = np.concatenate([np.ravel(w['pairs']) for w in machine['worlds']])
    outside = np.setdiff1d(np.arange(len(y)), np.r_[used, m])
    v = np.asarray(machine['axes'][1])
    control = [tally(outside[v[outside] == j]) for j in range(len(machine['layers']))]
    for w in machine['worlds']:
        table = {}
        ports = np.setdiff1d(w['pairs'], m)
        for p in ports:
            a, b = (int(l[p]) for l in lanes)
            if a != b:
                table.setdefault(tuple(sorted((a, b))), int(p))
        choices.append(table)
        votes.append(tally(ports))
    signature = max(choices[0].keys() & choices[1].keys())
    bits = [table[signature] for table in choices]
    lengths, next_state = [], []
    for p in bits:
        actual = read(machine, masks, p)
        pair = [r['lengths'][0] for r in actual]
        assert tuple(sorted(pair)) == signature
        assert all(r['endpoint'] == w['endpoint'] for r, w in zip(actual, machine['worlds']))
        lengths.append(pair)
        next_state.append(int(np.argmax([sum(r['lengths']) for r in actual])))
    return dict(mask=0, pulse=''.join(symbols), votes=votes, outside=control, ports=bits,
                lengths=lengths, transition=next_state)


if __name__ == '__main__':
    for name in sys.argv[1:]:
        obj = json.loads(Path(name).read_text())
        file = Path(__file__).resolve().parent.parent / 'M15' / ('packet%d.json' % obj['n'])
        masks = json.loads(file.read_text())['masks']
        for p in [None, *obj['switch']['ports']]:
            routes = read(obj, masks, p)
            scores = [sum(r['lengths']) for r in routes]
            winners = [w['t'] for w, score in zip(obj['worlds'], scores) if score == max(scores)]
            print(json.dumps(dict(n=obj['n'], bit=p, routes=routes, select=winners), separators=(',', ':')))
