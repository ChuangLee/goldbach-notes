"""X121's one-stage pump, with two periodic drives and an intervention on its memory."""
from collections import Counter
from itertools import product
from math import exp, fsum
import json


def drive(phase, gap):
    f, g = (1, -1, 1, -1), (1, 1, -1, -1)
    return ''.join(('XY' if phase * a > 0 else 'YX')
                   + ('YZ' if b > 0 else 'ZY') + 'Y' * gap for a, b in zip(f, g))


def rotations(w):
    return [w[j:] + w[:j] for j in range(len(w))]


def compare(gap):
    left, right = [drive(phase, gap) for phase in (1, -1)]
    assert right not in rotations(left) + rotations(left[::-1])
    for key in 'XYZ':
        assert right.replace(key, '') in rotations(left.replace(key, ''))
    def pairs(w):
        return [Counter(zip(w, rot)) for rot in rotations(w)]
    assert pairs(left) == pairs(right)
    assert Counter(s[:gap+3] for s in rotations(left)) == Counter(s[:gap+3] for s in rotations(right))
    def marker(w):
        return sum(s[0] + s[gap+1] + s[gap+3] == 'ZXZ' for s in rotations(w))
    assert [marker(left), marker(right)] == [1, 0]
    return left, right


# Uniformization at rate 4. The last component integrates net current from 6 to 7.
# Vertices 0/1, 2/3, 4/5, 6/7 are u0, v1, w1, u1 of X121/transplant/PUMP.md.
def step(state, mode, duration=.6):
    edges = [(6, 7)] + [e for t, a in product(range(2), repeat=2)
                       for e in [(a, 2+2*t+a), (2+2*t+a, 6+(t ^ a))]]
    mass = [1] * 8
    if mode == 'X':
        mass[0] = 2
    if mode == 'Y':
        mass[2] = mass[3] = 2
    weight = exp(-4 * duration)
    out = [weight * x for x in state]
    for j in range(1, 40):
        update = state.copy()
        for u, v in edges:
            flux = (state[u] / mass[u] - state[v] / mass[v]) / 4
            if u == 6:
                if mode == 'Z':
                    flux *= 2
                update[8] += flux
            update[u] -= flux
            update[v] += flux
        state = update
        weight *= 4 * duration / j
        out = [y + weight * x for x, y in zip(state, out)]
    return out


def run(w, periodic=False):
    p = [1 / 8] * 8
    for _ in range(100):
        s = p + [0.]
        for mode in w:
            s = step(s, mode)
        norm = fsum(s[:8])
        assert abs(norm - 1) < 1e-12
        if not periodic or max(abs(x - y) for x, y in zip(s, p)) < 2e-14:
            return s[8]
        p = [x / norm for x in s[:8]]
    raise ArithmeticError('periodic orbit did not converge')


def reset(w, n):
    return fsum(run(s[:n]) for s in rotations(w)) / len(w)


if __name__ == '__main__':
    u, v = compare(1)
    assert reset(u, 4) == reset(v, 4)
    restored = [reset(w, 5) for w in (u, v)]
    steady = [run(w, periodic=True) for w in (u, v)]
    assert restored[0] > restored[1] and steady[0] < steady[1]
    for c in 'XYZ':
        for w in (u, v):
            assert abs(run(w.replace(c, ''), periodic=True)) < 1e-12
    delays = []
    for r in (1, 4, 8, 16, 32):
        a, b = compare(r)
        delays.append([r, run(a, True) - run(b, True)])
    print(json.dumps(dict(words=[u, v], dt=.6, reset4=reset(u, 4), reset5=restored,
                          periodic=steady, periodic_gap=delays), indent=2))
