"""Cross the two M16 projections. Read only boundary imbalances at the decoder."""
import json
from pathlib import Path
import sys

from splice import decode, emit, unit, unpack

HERE = Path(__file__).resolve().parent


def save(folder, name, data):
    (folder / (name+'.json')).write_text(json.dumps(data, separators=(',', ':'))+'\n')


def axes(machine):
    x, v = machine['axes']
    tilts = sorted({t for row in machine['proposals'] for t in row}, key=abs)
    return [[len(machine['layers'])*a+t*b for a, b in zip(x, v)] for t in tilts]


def measure(book, left, right, target, xs, ys):
    points = {left[i] for i in xs}
    live = set(ys)
    # Separate input rails. A reflected mark sets the graph variant, a
    # mask on the other side changes which lamps are clamped.
    return emit(book, (target-y in points for y in right),
                (i in live for i in range(len(right))))


def scan(book, left, right, target):
    n = len(left)
    masks = [range(n)] + [[i for i in range(n) if i >> b & 1]
                          for b in range((n-1).bit_length())]
    return dict(size=n, signals=[measure(book, left, right, target, m, range(n))
                                 for m in masks])


def mix(book, folder, n):
    machine = json.loads((HERE.parent/'M16'/f'fork{n}.json').read_text())
    masks = json.loads((HERE.parent/'M15'/f'packet{n}.json').read_text())['masks']
    left, right = axes(machine)
    target = (min(left)+max(left)+min(right)+max(right))//2
    original = decode(book, scan(book, left, right, target))
    # On the only port moving furthest, let the two inputs meet halfway.
    shifts = [abs(x-y) for x, y in zip(left, right)]
    pivot, = [i for i, v in enumerate(shifts) if v == max(shifts)]
    left[pivot] = right[pivot] = (left[pivot]+right[pivot])//2
    assert len(set(left)) == len(set(right)) == n
    tape = scan(book, left, right, target)
    pairs = decode(book, tape)
    save(folder, 'tape'+str(n), tape)
    save(folder, 'pairs'+str(n), pairs)

    def edges(rows):
        return {tuple(sorted(e)) for e in rows}
    added, = edges(pairs) - edges(original)
    join = [pairs[0], list(added)]
    assert pivot in added and edges(original) <= edges(pairs)
    masked = []
    for m in masks:
        signals = [measure(book, left, right, target+k, m, m) for k in (0, 1)]
        masked.append([len(unpack(book, n, m, v)) for v in signals])
        assert signals[0] == 0
    # Only now compare the decoded pairs with the old two lists.
    worlds = [edges(w['pairs']) for w in machine['worlds']]
    assert edges(pairs) == set.union(*worlds)
    assert sorted(pairs) == sorted([b, a] for a, b in pairs)
    result = dict(size=n, target=target, pivot=pivot, join=join, before=len(original),
                  ordered=len(pairs), loops=[i for i, j in pairs if i == j],
                  union=len(edges(pairs)), sizes=list(map(len, worlds)), masked=masked)
    print(result)
    return result


if __name__ == '__main__':
    dest = Path(sys.argv[1])
    book = json.loads((dest/'tiles.json').read_text())
    save(dest, 'unit', unit(book['tiles'], 1899))
    save(dest, 'mix', [mix(book, dest, n) for n in (563, 1899)])
