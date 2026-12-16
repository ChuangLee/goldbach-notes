"""Compile aggregate short-divisor queries, without access to a hidden bag.

A positive tag d means d|x. A negative tag -d means d|(N-x).
Only the public list of possible signatures goes into compile_plan.
"""
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import combinations
from math import isqrt, prod


def primes(r):
    flags = bytearray([1]) * (r + 1)
    flags[:2] = bytes(2)
    for p in range(2, isqrt(r) + 1):
        if flags[p]:
            flags[p*p::p] = bytes((r - p*p) // p + 1)
    return [i for i, b in enumerate(flags) if b]


@dataclass(frozen=True)
class Side:
    m: int
    rad: int
    tags: tuple
    packs: tuple


def side(n, r, ps):
    """All short divisors and a minimum packing of the visible prime powers."""
    blocks, support = [], []
    for p in ps:
        if p*p > n:
            break
        if n % p:
            continue
        a = 1
        while n % p == 0:
            n //= p
            if a*p <= r:
                a *= p
        blocks.append(a)
        support.append(p)
    if 1 < n <= r:
        blocks.append(n)
        support.append(n)
    m = prod(blocks)
    rad = prod(support)
    ds = [1]
    for p, a in zip(support, blocks):
        new = []
        while a > 1:
            new.extend(d*a for d in ds if d*a <= r)
            a //= p
        ds.extend(new)
    packs = [] if m == 1 else [m]
    if m > r:
        # Two blocks may be taken coprime. The smaller prime powers are indivisible here.
        unitary = [1]
        for b in blocks:
            unitary.extend([u*b for u in unitary if u*b <= r])
        d = max(unitary)
        if m // d <= r:
            packs = [d, m // d]
        else:
            packs = []
            for b in sorted(blocks, reverse=True):
                for k, v in enumerate(packs):
                    if v*b <= r:
                        packs[k] *= b
                        break
                else:
                    packs.append(b)
    assert len(packs) <= 3 and prod(packs) == m
    return Side(m, rad, tuple(sorted(ds[1:])), tuple(sorted(packs)))


def public(N, domain):
    """Compute the public map from possible addresses to signatures."""
    r = isqrt(N)
    ps = primes(r)
    sides, rows = {}, {}
    for x in domain:
        if not 0 < x < N or x in rows:
            raise ValueError(x)
        pair = []
        for n in (x, N-x):
            s = side(n, r, ps)
            sides.setdefault(s.m, s)
            pair.append(s.m)
        rows[x] = tuple(pair)
    return sides, rows


def tags(sig, sides):
    return sides[sig[0]].tags + tuple(-d for d in sides[sig[1]].tags)


def moments(hist, sides, order):
    ans = Counter()
    for sig, count in hist.items():
        ds = tags(sig, sides)
        for j in range(order+1):
            for q in combinations(ds, j):
                ans[q] += count
    return ans


def _oriented(i, blocks):
    return tuple(d if i == 0 else -d for d in blocks)


def _onehot(cells, sides, i):
    """Isolate classes by a single opposite tag or its complement."""
    todo = sorted(cells)
    assert 1 <= len(todo) <= 3
    while len(todo) > 1:
        for d in sorted({d for s in todo for d in sides[s[1-i]].tags}):
            hit = [s for s in todo if s[1-i] % d == 0]
            if hit and len(hit) < len(todo):
                positive = len(hit) == 1
                pivot = hit[0] if positive else next(s for s in todo if s not in hit)
                yield pivot, (d if i == 1 else -d), positive
                todo.remove(pivot)
                break
        else:
            raise AssertionError("distinct signatures were not separated")
    yield todo[0], None, True


def compile_plan(N, sides, rows, full=False):
    """Return an integer triangular plan for wide or narrow public windows.

    full=True recovers the full signature histogram on ratio-at-most-two
    windows (strict endpoint ratio). Otherwise recover the joint prime
    support histogram, which already determines all interior prime pairs.
    """
    if full and rows:
        for coordinate in (rows, [N-x for x in rows]):
            if max(coordinate) >= 2*min(coordinate):
                raise ValueError("use full=False on wider windows")
    r = isqrt(N)
    active = set(rows.values())
    steps = []
    for phase in (3, 2):
        for i in (0, 1):
            groups = defaultdict(set)
            for s in active:
                z = sides[s[i]]
                if ((phase == 3 and len(z.packs) == 3) or
                    (phase == 2 and (z.m if full else z.rad) > r)):
                    groups[z.m].add(s)
            for m in sorted(groups, reverse=True):
                cells = groups[m]
                base = _oriented(i, sides[m].packs)
                assert (len(base) == 3 and len(cells) == 1) or len(base) == 2
                for pivot, d, positive in _onehot(cells, sides, i):
                    q = base if d is None else (base + (d,) if i == 0 else (d,) + base)
                    # A complemented selector uses two counts. The base total
                    # is also used for the last pivot of this very group.
                    steps.append((pivot, q, () if positive else base))
                active.difference_update(cells)
    projection = {s: s if full else tuple(sides[v].rad for v in s)
                  for s in set(rows.values())}
    for a, b in sorted({projection[s] for s in active}, reverse=True):
        assert a <= r and b <= r
        q = tuple(d for d in (a, -b) if abs(d) > 1)
        steps.append((None, q, (), (a, b)))
    return projection, steps


def compile_inverse(sides, rows, projection, steps):
    """Store the sparse incidences once. Each pivot has unit coefficient."""
    cells = sorted(set(rows.values()))
    index = defaultdict(set)
    for s in cells:
        for d in tags(s, sides):
            index[d].add(s)

    def hits(q):
        if not q:
            return cells
        first = min(q, key=lambda d: len(index[d]))
        return [s for s in index[first] if all(s in index[d] for d in q)]

    active = set(cells)
    known = {}
    grouped = defaultdict(set)
    for s in cells:
        grouped[projection[s]].add(s)
    system = []
    for k, step in enumerate(steps):
        pivot, q, complement = step[:3]
        selection = hits(q) if not complement else set(hits(complement)).difference(hits(q))
        key = projection[pivot] if pivot is not None else step[3]
        expected = {pivot} if pivot is not None else grouped[key]
        unexplained = set()
        deps = set()
        for s in selection:
            if s in active:
                unexplained.add(s)
            else:
                deps.add(known[s])
        assert expected and unexplained == expected, (q, expected, unexplained)
        for s in expected:
            known[s] = k
        active.difference_update(expected)
        if pivot is not None:
            grouped[key].remove(pivot)
        system.append((key, q, complement, tuple(sorted(deps))))
    assert not active
    return system


def readouts(system):
    return {q for _, q, _, _ in system} | {c for _, _, c, _ in system if c}


def decode(system, counts):
    """Only counts at the preselected coordinates are available online."""
    values = []
    result = Counter()
    for key, q, complement, deps in system:
        a = counts[q]
        if complement:
            a = counts[complement] - a
        a -= sum(values[k] for k in deps)
        values.append(a)
        result[key] += a
    return result


def formula(system, target):
    """Transpose the triangular solve. Output any requested linear statistic."""
    coeff = Counter()
    residual = [int(target(key)) for key, *_ in system]
    for k in reversed(range(len(system))):
        _, q, complement, deps = system[k]
        w = residual[k]
        if not w:
            continue
        if complement:
            coeff[complement] += w
            coeff[q] -= w
        else:
            coeff[q] += w
        for j in deps:
            residual[j] -= w
    return {q: a for q, a in coeff.items() if a}
