"""Integer autocorrelation, exact residue labels, and self-sum coverage (standard library)."""
from collections import Counter
from itertools import combinations
from math import gcd, lcm
import json

A = (0, 1, 2, 3, 4, 7, 9, 11, 14, 15, 16)
B = (0, 1, 2, 3, 5, 7, 8, 12, 14, 15, 16)


def all_sets(L, fringe=False):
    endpoints = {0, L}
    if fringe:
        endpoints.update((1, L - 1))
    free = sorted(set(range(L + 1)) - endpoints)
    for size in range(len(free) + 1):
        for c in combinations(free, size):
            yield tuple(sorted((*endpoints, *c)))


def diffs(S):
    return tuple(sorted(y - x for x, y in combinations(S, 2)))


def sums(S):
    return Counter(x + y for x in S for y in S)


def seed():
    counts = []
    for L in range(1, 17):
        chain = {}
        n = 0
        for S in all_sets(L, fringe=True):
            n += 1
            key = diffs(S)
            full = len(sums(S)) == 2 * L + 1
            if key in chain and full != chain[key]:
                assert L == 16
                break
            chain[key] = full
        counts.append(n)
    assert diffs(A) == diffs(B)
    a, b = sums(A), sums(B)
    assert set(a) == set(range(33)) and set(b) == set(a) - {25}
    return dict(A=A, B=B, checked_by_diameter_until_first_collision=counts,
                common_difference=[sum(x + d in A for x in A) for d in range(17)],
                self_sum=[[int(t[i]) for i in range(33)] for t in (a, b)])


def digital(S, k, r):
    t = list(range(r))
    for _ in range(k):
        t = [33 * x + y for x in t for y in S]
    return t


def table(S, k, M, r=1):
    return [6 * M * x + y for x in digital(S, k, r)
            for y in range(1, 4 * M) if gcd(y, M) == 1]


def binned(S, q):
    out = Counter((x % q, y - x) for x, y in combinations(S, 2))
    out.update((x % q, 0) for x in S)
    return out


def noise(x, y):
    # Positive d plus d=0 suffice by symmetry. At q > diameter, cells are binary.
    first = None
    largest = dict(error=0)
    for q in range(1, x[-1] - x[0] + 2):
        a, b = binned(x, q), binned(y, q)
        for sign, ab in ((1, a - b), (-1, b - a)):
            if not ab:
                continue
            if first is None:
                first = q
            (r, d), val = ab.most_common(1)[0]
            if val > largest["error"]:
                counts = [a[r, d], b[r, d]]
                assert counts[0] - counts[1] == sign * val
                largest = dict(error=val, q=q, r=r, d=d, counts=counts)
    return dict(first_modulus=first, largest=largest)


def windows(S, w, M):
    # All pairs of nonempty w-bit words. Empty words follow by subtraction.
    masks = Counter()
    for x in S:
        for j in range(w):
            masks[x - j] |= 1 << j
    return Counter((x % M, y - x, a, b) for x, a in masks.items()
                   for y, b in masks.items() if y >= x)


def triples(S, h, j):
    points = set(S)
    return sum(x + h in points and x + j in points for x in points)


def test_pair(k, M, r=1, direct=False):
    x, y = (table(S, k, M, r) for S in (A, B))
    D = 6 * M
    assert x[0] == y[0] == 1 and x[-1] == y[-1]
    assert binned(x, M) == binned(y, M)
    L = x[-1] - 1
    sx, sy = sums(x), sums(y)
    assert all(n in sx for n in range(M, 2 * L + 4 - M, 2))
    assert all(n in sy for n in range(M, 7 * M, 2))
    assert sx[153 * M] > 0 == sy[153 * M]
    t = [triples(Z, 4 * D, 16 * D) for Z in (x, y)]
    u = [triples(Z, 2 * M + 2, 2 * D) for Z in (x, y)]
    assert t == [len(x) // 11, 0] and u[0] - u[1] == r * 11 ** (k - 1)
    result = dict(k=k, M=M, repeats=r, diameter=L, size=len(x),
                  self_sum_sizes=[len(sx), len(sy)], target=153 * M,
                  target_counts=[sx[153 * M], sy[153 * M]],
                  triple=t, gap_probe=u)
    if direct:
        tests = {}
        for w in (2 * M + 2, 2 * M + 3):
            ca, cb = windows(x, w, M), windows(y, w, M)
            tests[w] = sum((ca - cb).values())
        assert tests[2 * M + 2] == 0 < tests[2 * M + 3]
        result["two_window_positive_variation_by_length"] = tests
        result["all_moduli"] = noise(x, y)
    return result


def encode(S, moduli):
    X = set(S)
    L = max(X)
    for m in range(1, L // 2 + 1):
        d = L - m
        q = next(q for q in moduli if m % q)
        yield sum(i in X and i + d in X for i in range(0, m + 1, q)) % 2
        if m != d:
            yield sum(i in X and i + d in X for i in range(m + 1)) % 2


def decode(L, moduli, bits):
    b = iter(bits)
    a = [1] + [0] * (L - 1) + [1]
    for m in range(1, L // 2 + 1):
        d = L - m
        q = next(q for q in moduli if m % q)
        a[d] = (next(b) - sum(a[i] * a[i + d] for i in range(q, m, q))) % 2
        if m != d:
            a[m] = (next(b) - sum(a[i] * a[i + d] for i in range(m))) % 2
    assert next(b, None) is None
    return tuple(i for i, x in enumerate(a) if x)


def check_decoder():
    tested = 0
    for L in range(1, 15):
        Q, M = 1, 1
        while M <= L // 2:
            Q += 1
            M = lcm(M, Q)
        mods = range(2, Q + 1)
        for S in all_sets(L):
            bits = list(encode(S, mods))
            assert len(bits) == L - 1 and decode(L, mods, bits) == S
            tested += 1
    M = 6
    x, y = (0, M, 3 * M), (0, 2 * M, 3 * M)
    assert all(binned(x, q) == binned(y, q) for q in (2, 3, 6))
    assert sums(x)[M] != sums(y)[M]
    return dict(all_binary_tables_through_diameter_14=tested,
                collision_at_3M=[x, y], counts_at_M=[sums(x)[M], sums(y)[M]])


if __name__ == "__main__":
    report = dict(seed=seed(), decoder=check_decoder(),
                  examples=[test_pair(1, 6, direct=True), test_pair(2, 6), test_pair(1, 12, 3)],
                  exact_digital_sizes=[dict(k=k, size=11**k, good=33**k, bad=32**k)
                                       for k in (1, 2, 10, 100)])
    print(json.dumps(report, ensure_ascii=False, indent=2))
