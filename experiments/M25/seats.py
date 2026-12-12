"""Keep each tied M24 observer. Read its three options with the old action rules."""
from pathlib import Path
import json
import sys
import numpy as np

from moves import HERE, inputs, observe, positions, save
from jump import at, load
sys.path.insert(0, str(HERE.parent/'M24'))
from loop import inflate, invent, pack
from action import cells, orbit, clock, fold
from blind import sounds


def listen_all(w):
    planes, triple, _ = invent(inflate(hex(w)))
    a, b, c = triple
    start = [(a, c), (b, c)]
    seed = tuple(int(q.d[e]) for q, e in zip(planes, start))
    wires = orbit(planes, seed, [(b, a)])
    time = clock(set(cells(planes)) | wires, fold(planes, seed))
    back = [q.op(j, i) for q, (i, j) in zip(planes, start)]
    whole = sounds(planes, back, time, [q.d for q in planes])
    radius = np.where(whole.min(axis=1) < 0, -1, whole.max(axis=1))
    seats = np.flatnonzero(radius == radius[radius >= 0].min())
    coords = list(positions(w))
    rows = []
    for seat in seats:
        signals = [whole[seat].tolist()]
        moves = [[], [b, a], [a, b]]
        for i, j in moves[1:]:
            rays = [q.op(i, j)[q.d[seat]] for q in planes]
            signals.append(sounds(planes, back, time, rays).tolist())
        again, _ = pack(signals)
        assert again == hex(w)
        # M24 keeps the earliest complete signal, with the unmoved row first.
        finish, which = min((max(v), i) for i, v in enumerate(signals) if min(v) >= 0)
        buckets = {}
        for t, x in zip(signals[which], coords):
            buckets.setdefault(t, []).append(x)
        assert max(map(len, buckets.values())) <= 2
        hits = [pts for t, pts in sorted(buckets.items()) if t == 0 or len(pts) == 2]
        mids = sorted({(pts[0]+pts[-1])//2 for pts in hits})
        fixed = sum(1 << pts[0] for pts in hits if len(pts) == 2)
        rows.append(dict(seat=coords[seat], move=moves[which], times=list(map(max, signals)),
                         last=finish, centers=mids, hits=len(hits), left=hex(fixed)))
    return dict(triple=triple, rows=rows)


def play(root):
    worlds, timer = [json.loads((root/name).read_text()) for name in ('worlds.json', 'clock.json')]
    kernel, sync = load(root)
    source = inputs()
    guest = [int(x, 16) for x in worlds['guest']]
    out = {}
    for label, pair in [('source', source), ('guest', guest), ('sync', sync)]:
        out[label] = [listen_all(w) for w in pair]
        if label != 'sync':
            for x, item in zip(pair, out[label]):
                assert all(int(row['left'], 16) == observe(x)[1] for row in item['rows'])
    _, later = at(10**12, int(timer['rule'], 16), [int(s, 16) for s in timer['path']],
                  kernel, [source, sync])
    out['trillion'] = [[listen_all(w) for w in pair] for pair in later]
    return out


if __name__ == '__main__':
    dest = Path(sys.argv[1])
    save(dest/'seats.json', play(dest))
