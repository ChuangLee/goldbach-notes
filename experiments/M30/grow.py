"""Let two old read heads name the four phases. Find a disjoint family of rotors."""
from pathlib import Path
import json
import sys

from dial import Dial, drop, make_shift, mix, pack
HERE = Path(__file__).resolve().parent
PREV = HERE.parent/'M29'
sys.path.insert(0, str(PREV))
from braid import groups, SWAP
from plane import letters, response, INDEX
from echo import eliminate, parity, reduce_word, save, worlds

ring = [int(x, 16) for x in json.loads((PREV/'return.json').read_text())['ring']]
splice = json.loads((PREV/'splice.json').read_text())
heads = json.loads((PREV/'switch.json').read_text())['erased']
wire = splice['bridge'][0]
offsets = [0]+[v['delta'] for v in splice['variants']]
offsets = [int(v, 16) if isinstance(v, str) else v for v in offsets]
offsets.append(offsets[1] ^ offsets[2])
panels = [letters([z ^ d for z in ring]) for d in offsets]
sums = groups(panels[0])
units = [1 << i for i in range(62)]


def compose(board, n):
    dest = list(range(4))
    for p, q in reversed(sums[n]):
        a, b = SWAP[board[p]], SWAP[board[q]]
        dest = [a[b[a[t]]] for t in dest]
    return dest


def still(action):
    fixed = [i for i, j in enumerate(action) if i == j]
    return fixed[0] if len(fixed) == 1 else None


def pick():
    used, tests, selected = set(), [], []
    for n in sorted(sums, key=lambda m: (abs(m-splice['total']), m)):
        if len(sums[n]) != 2:
            continue
        ports = {x for pair in sums[n] for x in pair}
        if ports & used:
            continue
        silent = [still(compose(board, n)) for board in panels]
        if set(silent) != set(range(4)):
            continue
        # A common translation can replace either transposition by its opposite.
        # Use M29's single-contact complement rows before multiplying the swaps.
        rows = []
        for a, b in sums[n]:
            adjacent = (panels[0][a] & panels[0][b]).bit_count() == 1
            rows.append(response(b) ^ (response(a) if adjacent else 0))
        if eliminate(tests+rows)[1]:
            continue
        selected.append(n)
        tests.extend(rows)
        used.update(ports)
        if len(tests) == len(units):
            return selected
    raise ValueError('not enough independent contacts')


def measure(delta, selected):
    points = [r ^ delta for r in ring]
    board = letters(points)
    a, b = [compose(board, n) for n in heads]
    # Read both heads at the same phase, including the old fourth seat.
    names = [int(a[i] != i)+2*int(b[i] != i) for i in range(4)]
    assert sorted(names) == list(range(4))
    actions = [compose(board, n) for n in selected]
    renamed = [[names[permutation[names.index(i)]] for i in range(4)]
               for permutation in actions]
    contact, = {worlds(z)[0][1] >> INDEX[wire] & 1 for z in points}
    return pack(map(still, actions)), pack(map(still, renamed)), renamed, contact


def compile_dial(selected):
    readings = [measure(make_shift(u), selected) for u in [0]+units]
    raw, seen, _, contact = readings[0]
    assert len(eliminate([r ^ raw for r, _, _, _ in readings[1:]])[0]) == 62
    columns = [v ^ seen for _, v, _, _ in readings[1:]]
    base, hidden = eliminate(columns)
    assert len(base) == 60
    actions = [[None]*4 for _ in selected]
    for _, _, named, _ in readings:
        for i, move in enumerate(named):
            p = still(move)
            assert actions[i][p] in (None, move)
            actions[i][p] = move
    # Drop one whole symbol while retaining the other 60 bits.
    holes = [i for i in range(len(selected))
             if len(eliminate([drop(v, i) for v in columns])[0]) == 60]
    hole, = holes
    origin = drop(seen, hole)
    reduced, _ = eliminate([drop(v, hole) for v in columns])
    back = [reduce_word(reduced, e)[1] for e in units[:-2]]
    hidden_at = 2*hole

    def missing(x):
        return (x >> hidden_at) & 3

    checks = [missing(mix(v, columns)) for v in back]
    assert set(checks) == {0, 3}
    check = sum((v & 1) << i for i, v in enumerate(checks))
    assert missing(seen) == 3*parity(check & origin)
    listening = sum((r[3] ^ contact) << i for i, r in enumerate(readings[1:]))
    assert all(not parity(d & listening) for d in hidden)
    tap = sum(parity(v & listening) << i for i, v in enumerate(back))
    assert contact == parity(tap & origin)
    return dict(heads=heads, offsets=offsets, sums=selected, pairs=[sums[n] for n in selected],
                first=[compose(board, selected[0]) for board in panels],
                raw_rank=62, rank=len(base), hidden=[hex(make_shift(d)) for d in hidden],
                hole=hole, check=hex(check), contact=hex(tap), prime=wire,
                origin=hex(origin), back=list(map(hex, back)), actions=actions)


if __name__ == '__main__':
    data = compile_dial(pick())
    save(Path(sys.argv[1])/'dial.json', data)
    print('sum', data['sums'][0], 'four', data['first'])
    print('omit', data['sums'][data['hole']], data['check'], 'tap', data['contact'],
          'lost', data['hidden'])
