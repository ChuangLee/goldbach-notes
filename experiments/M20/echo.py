"""Two anonymous arrival relations in, an executable orbit out."""
import json
from pathlib import Path
import sys


def pairs(involution):
    return sorted([a, b] for a, b in involution.items() if a < b)


def both(edges):
    return {x: y for a, b in edges for x, y in ((a, b), (b, a))}


def fold(tape):
    middle, late = ([set(row) for row in tape[k]] for k in ('M', 'H'))
    down = {s: {t for t in row if late[t] and late[t] < late[s]}
            for s, row in enumerate(middle)}
    down = {s: v for s, v in down.items() if v}
    small = {s: v for s, v in down.items() if not any(w < v for w in down.values())}
    ends = set.union(*small.values())
    peer, back, take = {}, {}, {}
    for s in small:
        peer[s], = (t for t in middle[s] if s in middle[t] and late[t] == late[s])
    for t in ends:
        if late[t] & ends:
            back[t], = late[t] & ends
    for s, v in small.items():
        take[s], = v & back.keys()
    stop, = ends - back.keys()
    mark, = (s for s, v in small.items() if stop in v)
    assert both(pairs(peer)) == peer and both(pairs(back)) == back
    assert set(take.values()) == back.keys() and len(take) == len(back)
    # Retain only the wiring of the returns and the one non-return.
    seed = dict(peer=pairs(peer), back=pairs(back), mark=mark, stop=stop,
                state=[[s, t] for s, t in take.items()])
    assert phase(seed, take) == late[mark] & ends
    return seed


def phase(seed, state):
    s = seed['mark']
    return set(state.values()) - {state[s], state[both(seed['peer'])[s]]}


def orbit(seed):
    # No port numbers, signs, graph, closure or tick index.
    peer, back = both(seed['peer']), both(seed['back'])
    s, state, last = seed['mark'], dict(seed['state']), None
    seen, steps = {}, []
    while True:
        now = phase(seed, state)
        same = now == last
        key = tuple(sorted(state.items())), same
        if key in seen:
            return dict(repeat=seen[key], steps=steps)
        seen[key] = len(steps)
        bits = []
        for a, b in seed['back']:
            assert (a in now) ^ (b in now)
            bits.append(int(b in now))
        bits.append(int(state[s] in seed['back'][1]))
        steps.append(dict(state=sorted(state.items()), phase=sorted(now),
                          word=''.join(map(str, bits)), op='T' if same else 'R'))
        if same:
            a = state[s]
            swap = {a: back[a], back[a]: a}
            state = {i: swap.get(t, t) for i, t in state.items()}
        else:
            state = {i: state[peer[i]] for i in state}
        last = now


if __name__ == '__main__':
    obj = json.loads(Path(sys.argv[1]).read_text())
    seed = fold(obj) if 'M' in obj else obj
    print(json.dumps(orbit(seed), separators=(',', ':')))
