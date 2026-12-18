"""One fixed record and a factorial-size relation at a common cut in the input."""
from collections import Counter
from itertools import permutations, product
import json

from coast_faces import Q, band, total, greatest, encode
from replay import read, trace


def four_rows():
    p = [band(3, 4), band(1, 8) + band(2, 5) + band(3, 4),
         band(0, 12) + band(0, 1), band(5, 16) + band(8, 12)]
    q = [band(Q(7, 2), 4, 2), band(0, 8) + band(0, 2) + band(3, Q(7, 2), 2),
         band(2, 12) + band(2, 3) + band(8, 10), band(3, 16) + band(10, 12)]
    peaks = list(map(Q, [4, 8, 12, 16]))
    rho = total(p)
    w = tuple(r.mass() for r in p)
    assert w == tuple(r.mass() for r in q) == (1, 11, 13, 15)
    assert read(trace(p, peaks, 17)) == read(trace(q, peaks, 17))
    verify = {}
    for word in ('3214', '2341', '3241', '2314'):
        order = tuple((int(i) - 1,) for i in word)
        verify[word] = greatest(peaks, w, rho, Q(1), order)
    assert verify['3214'] and verify['2341'] and not verify['3241']
    return dict(records=list(rho.pieces()), greatest=verify)


def basic(m):
    D = 4*m + 1
    slots = [D*(i+1) for i in range(2*m)]
    start = [slots[-1] + D + (D+3)*i for i in range(m)]
    d, w = {}, {}
    for k, s in enumerate(slots):
        d['T', k] = s + 2
        w['T', k] = 1
    for j, name in enumerate(('P', 'Q')):
        for i, a in enumerate(start):
            d[name, i] = a + D + j + 1
            w[name, i] = d[name, i] - slots[j*m]
    assert len(set(d.values())) == 4*m
    labels = sorted(d, key=d.get)
    rho = total([band(s+1, s+2) for s in slots] +
                [band(s, d[label]) for s, label in zip(slots, labels[2*m:])] +
                [band(a, a+D, m-1) for a in start])
    assert rho.mass() == sum(w.values())
    return D, slots, start, d, w, rho, labels


def dominates(x, y):
    return all(sum(x[k:]) >= sum(y[k:]) for k in range(len(x)))


def test_pair(data, x, y, check_solver=False, check_trace=False):
    D, slots, start, d, w, rho, labels = data
    m = len(x)
    u = {('T', k): s+1 for k, s in enumerate(slots)}
    for j, order in enumerate((x, [m-1-i for i in y])):
        for i, k in enumerate(order):
            u[('P' if j == 0 else 'Q'), i] = slots[j*m + k]
    word = sorted(u, key=u.get)
    assert len(set(u.values())) == len(u)
    assert set(word[:2*m]) == {('T', j) for j in range(m)} | {('P', j) for j in range(m)}
    if check_solver:
        order = tuple((labels.index(label),) for label in word)
        answer = greatest([Q(d[z]) for z in labels], [Q(w[z]) for z in labels],
                          rho, Q(1), order)
        assert bool(answer) == dominates(x, y)
    # Construct every selected witness by independently assigning the late bands.
    free = {z: w[z] - (d[z]-u[z]) for z in labels}
    assert min(free.values()) >= 0
    extra = {z: [] for z in labels}
    for i in reversed(range(m)):
        remaining = D*(m-1)
        for j in range(i, m):
            for name in ('P', 'Q'):
                z = name, j
                amount = min(free[z], remaining)
                if amount:
                    extra[z].append((i, amount))
                    remaining -= amount
                    free[z] -= amount
        if remaining:
            assert not dominates(x, y)
            return False
    assert dominates(x, y) and sum(free.values()) == 0
    if check_trace:
        rows = [band(u[z], d[z]) + total([band(start[i], start[i] + D, Q(v, D))
                                         for i, v in extra[z]]) for z in labels]
        assert total(rows) == rho and [a.mass() for a in rows] == [w[z] for z in labels]
        L = max(d.values()) + 1
        H, F, S = read(trace(rows, [d[z] for z in labels], L))
        assert H == rho + band(0, L, Q(1, 2)) and S == 2
        assert F.a == {d[z]: w[z] for z in labels}
    return True


def isolated(k):
    """Two independent families of adjacent slot swaps. Exactly one bad input."""
    assert k >= 2 and k % 2 == 0
    m = 2*k + 2
    data = basic(m)
    remaining = [v for v in range(m) if v not in (0, k-1)]
    assert all(hi == lo+1 for lo, hi in zip(remaining[::2], remaining[1::2]))
    holes = []
    checked_traces = 0
    for bits in product(range(2), repeat=2*k):
        x = [0]*m
        y = [0]*m
        x[-1] = y[0] = k-1
        for i in range(k):
            low, high = i+1, m-2-i
            a, b = remaining[2*i:2*i+2]
            x[high], x[low] = a+bits[i], b-bits[i]
            y[high], y[low] = b-bits[k+i], a+bits[k+i]
        assert sorted(x) == sorted(y) == list(range(m))
        assert sum(x[m//2:]) - sum(y[m//2:]) == sum(bits)-1
        certify = sum(bits) == 1 or k == 2
        ok = test_pair(data, x, y, check_solver=k == 2, check_trace=certify)
        assert ok == any(bits)
        if not ok:
            holes.append(''.join(map(str, bits)))
        checked_traces += ok and certify
    assert holes == ['0'*(2*k)]
    return dict(bits=2*k, rows=4*m, tested=1 << (2*k), holes=holes,
                traces=checked_traces, generic_solver=1 << (2*k) if k == 2 else 0)


def main():
    out = {'small': four_rows(), 'families': [], 'isolated': [isolated(k) for k in (2, 4, 6)]}
    for m in range(2, 6):
        data = basic(m)
        words = list(permutations(range(m)))
        accepted = 0
        for x, y in product(words, repeat=2):
            ok = test_pair(data, x, y, check_solver=m <= 3,
                           check_trace=m <= 4 or x == y)
            assert x == y or not (ok and dominates(y, x))
            accepted += ok
        identities = Counter(sum((i+1)*v for i, v in enumerate(x)) for x in words)
        out['families'].append(dict(m=m, rows=4*m, tested=len(words)**2, passed=accepted,
                                    states_at_least=len(words), identity_submatrix=max(identities.values())))
    print(json.dumps(out, default=encode))


if __name__ == '__main__':
    main()
