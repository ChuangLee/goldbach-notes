"""Neighbouring sums on a fixed prime sample. Replay needs only integer arithmetic."""
from collections import Counter
from itertools import combinations
from math import comb, prod
from pathlib import Path
import json
import sys
import zlib

HERE = Path(__file__).resolve().parent
BASE = HERE.parent/'M46'
sys.path.insert(0, str(BASE))
from run import book, check_move, fiber, records, sieve

N = 65536
SMALL = (3, 5, 7, 11, 13)
PERIOD = prod(SMALL)
RULE = json.loads((BASE/'joint.json').read_text())['rule']


def sample():
    least = sieve(N)
    shapes = book(N, least)
    original = (BASE/'move.bin').read_bytes()
    move = check_move(N, least, shapes, RULE, original)
    assert move['scaled_bounds'][0][0] == 491*RULE['unit']
    ms = [m for m, *_ in records(N, least)]
    rows, joint, score = [], [], []
    ids = {}
    for tags, packet, value in fiber(N, least, shapes, RULE):
        rows.append([ids.setdefault(tag, len(ids)) for tag in tags])
        joint.append(packet[-1])
        score.append(value)
    return ms, rows, joint, score, [w-1 for w in original]


def moduli(rank):
    return [prod(block) for block in combinations(SMALL, rank)]


def table(xs, weights, d):
    bins = [0]*d
    for x, w in zip(xs, weights, strict=True):
        bins[x % d] += w
    return bins


def transform(xs, weights, ys, code):
    # Expand the anonymous bit into products of primitive tests. Interchanging xs
    # and ys applies its transpose, using the same short residue tables.
    out = [0]*len(ys)
    for rank, c in enumerate(code):
        if c:
            for d in moduli(rank):
                bins = table(xs, weights, d)
                for i, y in enumerate(ys):
                    out[i] += c*bins[-y % d]
    return out


def dictionary(ms, delta):
    for a, b in [(1, 0), (0, 1), (1, 1)]:
        word = [0, a, b, b, a, 0]
        code = [sum(comb(i, j)*(-1)**(i-j)*word[j] for j in range(i+1))
                for i in range(6)]
        offsets = range(2, 2*PERIOD, 2)
        mass = transform(ms, [1]*len(ms), offsets, code)
        shifts = [h for h, v in zip(offsets, mass) if 256 <= v <= len(ms)-256]
        signal = transform(ms, delta, shifts, code)
        sizes = [v for v in mass if 256 <= v <= len(ms)-256]
        yield dict(word=word, code=code, energy=sum(v*v for v in signal),
                   sizes=[min(sizes), max(sizes)], count=len(shifts)), shifts


def read(name):
    return json.loads(zlib.decompress((HERE/name).read_bytes()))


def write(path, data):
    path.write_bytes(zlib.compress(json.dumps(data, separators=(',', ':')).encode(), 9))


def replay():
    ms, rows, joint, score, delta = sample()
    options = list(dictionary(ms, delta))
    gate, shifts = max(options, key=lambda item: item[0]['energy'])
    denom, hidden = read('silent.z')
    assert denom > 0 and len(hidden) == len(ms) and max(map(abs, hidden)) <= denom
    totals = Counter()
    for row, w in zip(rows, hidden):
        for i in row:
            totals[i] += w
    assert not any(totals.values())
    for d in moduli(3):
        assert not any(table(ms, hidden, d))
    target = sum((denom+w)*s for s, w in zip(score, hidden))
    assert target < 0
    echo = transform(ms, hidden, shifts, gate['code'])
    energy = sum(v*v for v in echo)
    scale, old, taps = read('filter.z')
    assert scale > 0 and len(old) == len(totals) and len(taps) == len(shifts)
    back = transform(shifts, taps, ms, gate['code'])
    error = sum(abs(scale*j - sum(old[i] for i in row) - z)
                for row, j, z in zip(rows, joint, back))
    margin = 491*scale-error
    norm = sum(a*a for a in taps)
    assert margin > 0 and energy*norm >= (margin*denom)**2
    return dict(options=[v for v, _ in options], chosen=gate['word'],
                period=PERIOD, triples=moduli(3), loss=[error, scale],
                threshold=[margin*margin, norm], floor=margin*margin//norm,
                witness=dict(balance=round(target/denom, 7),
                             energy=round(energy/(denom*denom), 7),
                             changed=sum(w != 0 for w in hidden)))


if __name__ == '__main__':
    out = json.dumps(replay(), indent=2)+'\n'
    if len(sys.argv) > 1:
        Path(sys.argv[1]).write_text(out)
    else:
        print(out, end='')
