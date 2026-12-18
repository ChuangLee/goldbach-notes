"""Finite slope-2 endpoints, slope-4 paths. Exhaust every row subset, exactly."""
import json
import random
import sys
from itertools import pairwise
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "far"))
from replay import Q, atom, band, total, read, trace, encode


def snapshot(A, B, order, t):
    """Minimum Hall slack after reserving the mandatory two passes per row."""
    m = len(A)
    assert total(A) == total(B)
    assert [a.mass() for a in A] == [b.mass() for b in B]
    peaks = [a.knots()[-1] for a in A]
    assert peaks == [b.knots()[-1] for b in B]
    caps = []
    floor = []
    base = []
    for i, (a, b) in enumerate(zip(A, B)):
        left = sum(A[j].mass() for j in order[:order.index(i)])
        s = 2 * (t - left) / a.mass()
        phase = max(0, min(1, s))
        gamma = max(0, min(1, s - 1))
        lo = a.knots()[0] * (1 - phase) + min(a.knots()[0], b.knots()[0]) * phase
        floor.append(lo)
        c = (a + b) * Q(1, 2)
        caps.append(max(a.a.get(lo, 0), gamma * c.a.get(lo, 0)))
        base.append(band(lo, peaks[i], Q(1, 2)))
    supply = total(A) - total(base)
    needs = [a.mass() - z.mass() for a, z in zip(A, base)]
    assert min(needs) >= 0 and sum(needs) == supply.mass()
    events = sorted(set(supply.knots() + floor + peaks))
    cells = []
    for lo, hi in pairwise(events):
        mass = supply.level(lo) * (hi - lo)
        assert mass >= 0
        if mass:
            cells.append((mass, [mass if a <= lo and hi <= b else Q()
                                 for a, b in zip(floor, peaks)]))
    for z, mass in supply.a.items():
        cells.append((mass, [mass if a < z <= b else c if a == z else Q()
                             for a, b, c in zip(floor, peaks, caps)]))
    trial = []
    for mask in range(1, 1 << m):
        inds = [j for j in range(m) if mask >> j & 1]
        reach = sum(min(q, sum(v[i] for i in inds)) for q, v in cells)
        trial.append((reach - sum(needs[i] for i in inds), inds))
    slack, subset = min(trial)
    return dict(time=t, floors=floor, bottom_atom_limit=caps, worst=slack,
                minimizing_rows=[i + 1 for i in subset])


def test_pair(A, B):
    peaks = [a.knots()[-1] for a in A]
    assert peaks == sorted(peaks) and len(set(peaks)) == len(peaks)
    before = read(trace(A, peaks, peaks[-1] + 1))
    after = read(trace(B, peaks, peaks[-1] + 1))
    assert before[:2] == after[:2] and max(before[2], after[2]) <= 2
    frames = []
    for old, new in ((A, B), (B, A)):
        t = Q()
        for row in old:
            for k in range(8):
                r = snapshot(old, new, list(range(len(old))), t + k * row.mass() / 8)
                assert r["worst"] == 0
                frames.append(r)
            t += row.mass()
        r = snapshot(old, new, list(range(len(old))), t)
        assert r["worst"] == 0
        frames.append(r)
    return frames


def main():
    A = [band(2, 3, 2), band(3, 4, 2), band(3, 4, 2) + band(4, 5), band(1, 6)]
    B = [band(1, 3), band(2, 4), band(2, 5), band(3, 4, 3) + band(4, 6)]
    count = len(test_pair(A, B))
    wrong = snapshot(A, B, [3, 2, 1, 0], Q(10))
    assert wrong["worst"] == -Q(1, 2) and wrong["minimizing_rows"] == [1]

    # A pure plateau, an atom at the future bottom and a partially shared high atom.
    U = [atom(3, 4), band(1, 4) + atom(1, 1)]
    V = [band(1, 3) + atom(1, 1) + atom(3, 1), band(3, 4) + atom(3, 3)]
    frames = test_pair(U, V)
    count += len(frames)
    ramp = [f["bottom_atom_limit"][0] for f in frames[4:9]]
    assert ramp == [Q(i, 8) for i in range(5)]

    # Held-out profiles include atoms at endpoints as well as interior levels.
    rng = random.Random(261219)
    for _ in range(24):
        m = rng.randint(2, 6)
        payload = []
        for j in range(m):
            lo = rng.randint(0, 3)
            row = band(lo, 4)
            for k in range(8 - int(row.mass())):
                if rng.randrange(2):
                    row += atom(rng.randint(lo, 4), 1)
                else:
                    z = rng.randint(lo, 3)
                    row += band(z, z + 1)
            payload.append(row)
        left = [p + band(4, 5 + j) for j, p in enumerate(payload)]
        rng.shuffle(payload)
        right = [p + band(4, 5 + j) for j, p in enumerate(payload)]
        count += len(test_pair(left, right))
    print(json.dumps(dict(high_first=wrong, low_first_checked=count, atomic_ramp=ramp,
                          seed=261219, held_out=24), default=encode))


if __name__ == "__main__":
    main()
