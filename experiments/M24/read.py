"""The two pulse tapes can be played using just the standard library."""
from collections import defaultdict
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent


def read(path):
    return json.loads(path.read_text())


def hear(tape):
    # A missing arrival (-1) cannot finish the race.
    radius = tape['radius']
    seat = min((t, i) for i, t in enumerate(radius) if t >= 0)[1]
    assert seat == tape['seat']
    complete = [(max(row), i) for i, row in enumerate(tape['signals']) if min(row) >= 0]
    last, choice = min(complete)
    bins = defaultdict(list)
    for port, k in enumerate(tape['signals'][choice]):
        bins[k].append(port)
    assert max(map(len, bins.values())) <= 2
    hits = []
    for k, row in sorted(bins.items()):
        if k == 0:
            v, = row
            hits.append([0, v, v])
        elif len(row) == 2:
            hits.append([k, *row])
    return dict(n=len(radius), seat=seat, move=tape['moves'][choice], last=last, hits=hits)


def play(dest):
    both = [hear(read(dest/f'pulse{n}.json')) for n in (563, 1899)]
    relay = read(dest/'relay.json')
    assert [r for r in both[1]['hits'] if r[0]] == relay['twice']['hits']
    return both


def compare(rows):
    # Open the older tapes only after both outputs are frozen.
    old = HERE.parent/'M21'
    sys.path.insert(0, str(old))
    from splice import decode
    for r in rows:
        n = r['n']
        before = decode(read(old/'tiles.json'), read(old/f'tape{n}.json'))
        pairs = [[i, j] for _, i, j in r['hits']]
        assert sorted(pairs) == sorted([i, j] for i, j in before if i <= j)
        print(n, r['seat'], r['move'], r['last'], len(pairs), flush=True)


if __name__ == '__main__':
    result = play(Path(sys.argv[1]))
    compare(result)
    Path(sys.argv[2]).write_text(json.dumps(result, separators=(',', ':'))+'\n')
