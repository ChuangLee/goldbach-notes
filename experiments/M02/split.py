"""Infer a finite observer from readouts and synthesize an erasure-tolerant bit code."""
from itertools import product


def machine():
    # Learn residual classes by extending the suffix one symbol at a time.
    obs = [(int(i == 1), (-1)**i) for i in range(16)]
    for length in range(1, 9):
        blocks = [tuple(obs[i:i+length]) for i in range(9)]
        states = list(dict.fromkeys(blocks))
        orbit = [states.index(b) for b in blocks]
        succ = [{b for a, b in zip(orbit, orbit[1:]) if a == s} for s in range(len(states))]
        if all(len(t) == 1 for t in succ):
            break
    else:
        raise ValueError('increase horizon')
    advance = [next(iter(t)) for t in succ]
    reps = [orbit.index(i) for i in range(len(states))]
    return dict(output=[obs[i] for i in reps], step=advance,
                op=[[orbit[i+j] for j in reps] for i in reps], distinguish=length)


def walk(m, n):
    s = 0
    for _ in range(n):
        yield s
        s = m['step'][s]


def synthesize(m):
    # Hide the state with grade one. A code must recover the entire state.
    size = len(m['step'])
    counts = []
    for width in range(1, size+1):
        candidates = []
        for bit in product(range(2), repeat=size):
            if bit[m['step'][0]]:
                continue
            code = []
            for s in range(size):
                v = 0
                for _ in range(width):
                    v = 2*v+bit[s]
                    s = m['step'][s]
                code.append(v)
            if len(set(code)) == size:
                candidates.append((bit, code))
        counts.append(len(candidates))
        if candidates:
            bit, code = min(candidates)
            inverse = [-1]*(2**width)
            for s, v in enumerate(code):
                inverse[v] = s
            return dict(mask=bit, width=width, inverse=inverse, counts=counts)
    raise ValueError('no solution')


def stream(tables, m, codec):
    ids = [j for j, s in enumerate(walk(m, len(tables[4]))) if codec['mask'][s]]
    if 1 in ids:
        raise ValueError('masked read')
    # Supply the unit n=1 separately; the feed starts at N=4.
    return [0, codec['mask'][0]] + [sum(tables[n][j][j] for j in ids) % 2
                                    for n in range(4, max(tables)+1, 2)]


def decode(bits, codec):
    states = [None]
    for a in range(1, ((len(bits)-1) >> (codec['width']-1))+1):
        v = 0
        for k in range(codec['width']):
            v = 2*v+bits[a << k]
        state = codec['inverse'][v]
        if state < 0:
            raise ValueError('invalid word')
        states.append(state)
    return states


def pair(states, m, n):
    return [sum(m['output'][states[a]][k]*m['output'][states[n-a]][k]
                for a in range(1, n)) for k in (0, 1)]


def descend(tape, n):
    return tape[2*n]-sum((tape[2*a] & 1)*(tape[2*(2*n-a)] & 1) for a in range(1, 2*n, 2))


def taps(m, codec, boundary=False):
    """Minimize the number of taps for just the outputs; synthesize integer weights."""
    from itertools import combinations

    start = int(boundary)
    for count in range(1, codec['width']+1):
        for offsets in combinations(range(codec['width']), count):
            xs = []
            for state in range(start, len(m['step'])):
                word = []
                for d in range(codec['width']):
                    if d in offsets:
                        word.append(codec['mask'][state])
                    state = m['step'][state]
                xs.append([1]+word)
            rows = []
            for k in (0, 1):
                fits = [w for w in product(range(-2, 3), repeat=count+1)
                        if all(sum(u*v for u, v in zip(w, word)) == m['output'][i][k]
                               for i, word in enumerate(xs, start))]
                if fits:
                    rows.append(min(fits, key=lambda w: sum(map(abs, w))))
            if len(rows) == 2:
                return dict(offsets=offsets, weights=rows, unit=m['output'][0] if boundary else None)
    raise ValueError('no affine decoder')


def read_bits(bits, gate):
    out = [None]
    for a in range(1, ((len(bits)-1) >> max(gate['offsets']))+1):
        if a == 1 and gate['unit'] is not None:
            out.append(tuple(gate['unit']))
        else:
            x = [1]+[bits[a << d] for d in gate['offsets']]
            out.append(tuple(sum(u*v for u, v in zip(x, w)) for w in gate['weights']))
    return out
