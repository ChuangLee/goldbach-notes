"""Wire two M26 pair books together. A stalled preview rewrites both switches."""
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'M26'))
from echo import capture, combine, eliminate, label, live, parity, read, reduce_word, save, worlds

E = json.loads((HERE.parent/'M26/echo.json').read_text())
BIG, _, SMALL = E['books']
assert (BIG['target'], SMALL['target']) == (16006, 4174)
W = E['width']-1
C = 1 << W
FULL = C-1
ODD = 2*C-1
P = [int(x, 16) for x in SMALL['rows']]
Q = [int(x, 16) for x in BIG['rows']]
T = [int(x, 16) for x in BIG['step']]
WINDOWS = [int(x, 16) for x in E['windows']]
ALL = (1 << len(Q))-1


def axes(width):
    return [1 << i for i in range(width)]


def null(rows, width):
    return eliminate([read(x, rows) for x in axes(width)])[1]


def coordinates():
    # The two successors of any address differ by u. Find the first
    # observation that sees this perturbation with a delay of W-1 steps.
    impulse = [ODD ^ 1]
    for _ in range(W-1):
        impulse.append(combine(impulse[-1], T))
    rows = [next(r for r in null(impulse[:-1], W+1) if parity(r & impulse[-1]))]
    for _ in range(W):
        rows.append(read(rows[-1], T))
    assert read(impulse[0], rows[:-1]) == C//2
    base, free = eliminate([read(x, rows[:-1]+[ODD]) for x in axes(W+1)])
    assert not free
    inverse = [reduce_word(base, x)[1] for x in axes(W+1)]
    return rows[:-1], inverse, read(rows[-1], inverse)


COORD, BACK, FEEDBACK = coordinates()
S = [read(r, BACK) for r in P]
B = [read(r, BACK) for r in Q]


def address(x):
    return combine(x | C, BACK)


def register(z):
    return read(z, COORD)


def select():
    # A nonconstant parity of small pairs, blind to as long a prefix
    # as possible. The first dependency in book order breaks ties.
    for width in reversed(range(W)):
        for key in eliminate([r % (1 << width) for r in S])[1]:
            g = combine(key, S)
            if g & FULL:
                return width, key, g
    raise ValueError('no moving wire')


DELAY, KEY, G = select()


def first(bits):
    return (bits & -bits).bit_length()-1


def compile_banks():
    base, _ = eliminate(B)
    assert len(base) == W+1
    # Drop exactly the parity that would otherwise be appended.
    quiet, copy = [ALL ^ reduce_word(base, v)[1] for v in (FEEDBACK, FEEDBACK ^ 1)]
    fixed = next(i for i, r in enumerate(B) if r == C and quiet >> i & 1)
    pulse = first(KEY & read(C, S) & read(ODD, S))
    assert pulse >= 0
    return ((quiet, copy), (copy, quiet ^ (1 << fixed))), fixed, pulse


BANK, FIXED, PULSE = compile_banks()


def step(z, bank, extra=0, check=False):
    # Use only the original pair masks and the original window map here.
    small, big = read(z, P), read(z, Q)
    if check:
        pair = worlds(z)
        assert small == live(pair[0][0], SMALL['pairs'])
        assert big == live(pair[0][1], BIG['pairs'])

    def preview(mode, key):
        b = parity(big & BANK[mode][parity(small & key)])
        window = combine(z, WINDOWS) ^ (ODD if b else 0)
        return window ^ (1-parity(window)), b

    new, bit = preview(bank, KEY)
    trial = new
    stalled = read(z ^ trial, P) == 0 and not (extra & read(z ^ trial, Q))
    if stalled:
        bank ^= 1
        new, bit = preview(bank, KEY ^ (1 << PULSE))
    if check:
        raw = capture(pair[bit], W+1)
        assert new == raw ^ (1-parity(raw))
    return new, bank, stalled, trial


def orbit(z, bank, extra=0):
    seen, flips = {}, []
    while (z, bank) not in seen:
        k = len(seen)
        seen[z, bank] = k
        z, bank, flip, _ = step(z, bank, extra)
        if flip:
            flips.append(k)
    return list(seen), seen[z, bank], flips


def names(book, i):
    return [label(j) for j in book['pairs'][i]]


def build(dest):
    high, low = int(BIG['fixed'], 16), int(SMALL['fixed'], 16)
    assert (high, low) == (address(FULL), address(0))
    track, start, flips = orbit(high, 1)
    half = len(track)//2
    assert start == 0 and flips == [0, half] and track[half] == (low, 0)
    for i, (z, b) in enumerate(track[:half]):
        zz, bb = track[i+half]
        assert b != bb and z ^ zz == combine(FULL, BACK)
    for i in (0, 1, half-1, half, len(track)-1):
        assert step(*track[i], check=True)[:2] == track[(i+1) % len(track)]
    branches = []
    for book in [BIG, E['books'][1]]:
        z = int(book['runs']['echo']['z'], 16)
        path, pre, turns = orbit(z, 0)
        branches.append(dict(z=hex(z), entry=pre, period=len(path)-pre, flips=turns))
    data = dict(width=W, coord=list(map(hex, COORD)), back=list(map(hex, BACK)),
                feedback=hex(FEEDBACK), small=list(map(hex, S)), big=list(map(hex, B)),
                delay=DELAY, key=hex(KEY), g=hex(G), banks=[list(map(hex, a)) for a in BANK],
                fixed=[FIXED, names(BIG, FIXED)], pulse=[PULSE, names(SMALL, PULSE)],
                flips=flips, period=len(track), delta=hex(combine(FULL, BACK)),
                cycle=[[hex(z), b] for z, b in track], branches=branches)
    save(dest/'loom.json', data)
    print('delay', DELAY, 'key', hex(KEY), 'period', len(track), 'flips', flips, branches)


if __name__ == '__main__':
    build(Path(sys.argv[1]))
