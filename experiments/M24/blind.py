"""Race all observers on two native D tables. The tables choose their order and the ternary move."""
from pathlib import Path
import sys
import numpy as np
from action import action_read, cells, clock, fold, fuse, load, orbit, save


def invent(planes):
    # A real edge with a single witness contributes both endpoints to the vote.
    n = len(planes[0].d)
    x, y = np.triu_indices(n, 1)
    left, right = [q.face[q.d[x, y]].astype(np.int64) for q in planes]
    _, reps, count = np.unique((left << 32) + right, return_index=True, return_counts=True)
    once, many = reps[count == 1], reps[count > 1]
    votes = np.bincount(np.r_[x[once], y[once]], minlength=n)
    p, = np.flatnonzero(votes == votes.max())
    tips = np.r_[y[once[x[once] == p]], x[once[y[once] == p]]]
    candidates = []
    reads = []
    for order in ((0, 1), (1, 0)):
        q, r = [planes[k] for k in order]
        a, b = [{int(s.face[s.d[p, z]]): int(z) for z in tips} for s in (q, r)]
        assert len(a) == len(b) == len(tips)
        # Cross the two single-witness edges via a repeated one.
        edges = zip(left[many], right[many]) if order[0] == 0 else zip(right[many], left[many])
        paths = [(a[i], b[j]) for i, j in edges if i in a and j in b]
        shift, = {(int(q.d[i, j]), int(r.d[i, j])) for i, j in paths}
        i, j = paths[0]
        back = q.op(j, i)
        incoming = {int(t): k for k, t in enumerate(q.d[p]) if k != p}
        # A step backwards through the first table reverses a contact at p.
        flips = [(int(c), incoming[int(back[q.d[c, p]])]) for c in tips
                 if back[q.d[c, p]] in incoming]
        reads.append(dict(paths=len(paths), shift=shift, flips=sorted(flips)))
        for c, first in flips:
            second, = np.flatnonzero((q.d[:, first] == shift[0]) & (r.d[:, first] == shift[1]))
            candidates.append(([q, r], [first, int(second), c], list(order)))
    chosen, triple, order = candidates[0]
    assert len(candidates) == 1
    return chosen, triple, dict(pivot=int(p), tips=len(tips), orders=reads, order=order)


def sounds(planes, backwards, time, rays):
    # Read the raw letter and the same letter acted on by the reversed seed.
    # A read needs two defined faces. The first reachable face gives the tick.
    infinity = 1 << 29
    heard = np.full(rays[0].shape, infinity, np.int32)
    for mode in (0, 1):
        valid = np.ones_like(heard, bool)
        t = np.full_like(heard, infinity)
        for k, (q, z) in enumerate(zip(planes, rays)):
            if mode:
                z = action_read(backwards[k], z)
            valid &= z >= 0
            table = np.array([1+time.get(int(x) if k == 0 else ~int(x), infinity)
                              for x in q.face], dtype=np.int32)
            t = np.minimum(t, table[z])
        heard[valid] = np.minimum(heard[valid], t[valid])
    heard[heard == infinity] = -1
    heard[(rays[0] == planes[0].zero) & (rays[1] == planes[1].zero)] = 0
    return heard


def listen(planes, triple):
    a, b, c = triple
    start = [(a, c), (b, c)]
    seed = tuple(int(q.d[e]) for q, e in zip(planes, start))
    wires = orbit(planes, seed, [(b, a)])
    raw = cells(planes)
    time = clock(set(raw) | wires, fold(planes, seed))
    back = [q.op(j, i) for q, (i, j) in zip(planes, start)]
    whole = sounds(planes, back, time, [q.d for q in planes])
    radius = np.where(whole.min(axis=1) < 0, -1, whole.max(axis=1))
    seat, = np.flatnonzero(radius == radius[radius >= 0].min())
    signals = [whole[seat].tolist()]
    for i, j in [(b, a), (a, b)]:
        rays = [q.op(i, j)[q.d[seat]] for q in planes]
        signals.append(sounds(planes, back, time, rays).tolist())
    return dict(triple=triple, seed=seed, cells=len(raw), wires=len(wires),
                novel=len(wires-set(raw)), reached=len(time), radius=radius.tolist(),
                seat=int(seat), moves=[[], [b, a], [a, b]], signals=signals)


def emit(dest, n):
    planes, triple, trace = invent(load(dest, f'raw{n}-'))
    tape = listen(planes, triple)
    tape['birth'] = trace
    save(dest/f'pulse{n}.json', tape)
    print(n, triple, tape['seat'], [(min(v), max(v)) for v in tape['signals']], flush=True)


if __name__ == '__main__':
    out = Path(sys.argv[1])
    for size in (563, 1899):
        fuse(out, size, f'raw{size}-', size, [[], []])
        emit(out, size)
