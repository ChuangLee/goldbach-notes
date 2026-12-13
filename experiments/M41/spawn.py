"""Unordered surplus -> cyclic factorizations -> locally chosen complete rows."""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import gcd, isqrt


def factors(x):
    p = 3
    assert x > 1 and x % 2
    while p*p <= x:
        while x % p == 0:
            yield p
            x //= p
        p += 2
    if x > 1:
        yield x


def prime(x):
    return x > 2 and x % 2 and next(factors(x)) == x


def surplus(table):
    """Find two disjoint sets of rewrites returning their inputs plus the same bag."""
    seen = defaultdict(list)
    for size in range(1, len(table)+1):
        for chosen in combinations(table, size):
            left = Counter(x for r in chosen for x in table[r])
            left.subtract(chosen)
            if min(left.values()) < 0:
                continue
            bag = tuple(sorted(left.elements()))
            for previous in seen[bag]:
                if set(previous).isdisjoint(chosen):
                    yield previous, chosen, bag
            seen[bag].append(chosen)


def words(packet):
    # Cyclic orders of nonempty blocks of the factor multiset, up to rotation.
    divs = sorted({d for a in range(1, isqrt(packet)+1) if packet % a == 0
                   for d in (a, packet//a) if d > 1})

    def split(x):
        for a in divs:
            if a > x:
                break
            if x % a == 0:
                if x == a:
                    yield (a,)
                else:
                    for rest in split(x//a):
                        yield (a,)+rest

    for w in split(packet):
        if len(w) > 1 and w == min(w[i:]+w[:i] for i in range(len(w))):
            yield w


def spawn(packet):
    """The primitive return for each order. Neither center nor vertices are inputs."""
    def fold(w):
        z = 1
        for m in w[-2::-1]:
            z = 1-m*z
        return abs(z)

    for w in words(packet):
        d = packet-(-1)**len(w)
        raw = [fold(w[i:]+w[:i]) for i in range(len(w))]
        h = gcd(d, *raw)
        n, rs = d//h, tuple(r//h for r in raw)
        if n % 2 or len(set(rs)) < len(w) or not all(prime(r) and n % r for r in rs):
            continue
        assert all(r+m*s == n for r, m, s in zip(rs, w, rs[1:]+rs[:1]))
        yield n, w, rs


def close(packet):
    """Smallest disjoint family covering every surplus letter. One center per row."""
    need = set(factors(packet))
    candidates = [t for t in spawn(packet) if need.intersection(t[2])]
    for k in range(1, min(len(need), len(candidates))+1):
        families = combinations(candidates, k)
        for family in sorted(families, key=lambda f: len({n for n, _, _ in f})):
            roots = [r for _, _, rs in family for r in rs]
            if len(roots) != len(set(roots)) or not need.issubset(roots):
                continue
            return family


def choices(centers):
    # The caller will choose one *entire* expansion, including repeated factors.
    rows = {}
    for n in centers:
        for r in range(3, n-1, 2):
            if prime(r) and n % r:
                out = tuple(factors(n-r))
                if len(out) > 1:
                    rows.setdefault(r, {})[n] = out
    return rows


def core(rows):
    # Rows are anonymous here. Lose an option as soon as one output cannot fire.
    while True:
        kept = {r: {c: v for c, v in opts.items() if set(v) <= rows.keys()}
                for r, opts in rows.items()}
        kept = {r: opts for r, opts in kept.items() if opts}
        if kept == rows:
            return kept
        rows = kept


def reach(g, start):
    seen, todo = {start}, [start]
    for r in todo:
        for s in g[r]:
            if s not in seen:
                todo.append(s)
                seen.add(s)
    return seen


def sinks(g):
    # Small machines only. A reachable cone is minimal iff every point sees it all.
    cones = {frozenset(reach(g, r)) for r in g}
    for c in sorted(cones, key=lambda x: (len(x), sorted(x))):
        if not any(d < c for d in cones):
            yield sorted(c)


def select(rows, distinct):
    """Freeze one option per address and emit a closed communicating class."""
    for labels in product(*rows.values()):
        policy = dict(zip(rows, labels))
        graph = {r: rows[r][c] for r, c in policy.items()}
        for c in sinks(graph):
            if distinct and len({graph[r] for r in c}) != len(c):
                continue
            yield {r: policy[r] for r in c}


def mix(policy):
    return {r: tuple(factors(n-r)) for r, n in sorted(policy.items())}


def erase(g):
    # Byte count, then for each source byte length + zero-based output indices.
    # Order by the expanded words to avoid handing the reader the prime order.
    keys = sorted(g, key=lambda r: (len(g[r]), g[r], r))
    data = bytearray([len(keys)])
    for r in keys:
        out = sorted(keys.index(t) for t in g[r])
        data.extend([len(out), *out])
    return keys, bytes(data)


def read(data):
    a = iter(data)
    rows = [tuple(next(a) for _ in range(next(a))) for _ in range(next(a))]
    assert not list(a) and all(len(w) > 1 and max(w) < len(rows) for w in rows)
    return rows


def lift(g, rule):
    # M40 tag for edge r -> s is Omega((N-r)/s) mod 2, same for all s in a row.
    d = len(rule[0])
    graph = {(r, i): [(s, rule[(len(row)-1) % 2][i]) for s in set(row)]
             for r, row in g.items() for i in range(d)}
    return sorted(len({j for r, j in component if r == min(g)})
                  for component in sinks(graph))


if __name__ == '__main__':
    import sys
    from pathlib import Path
    if sys.argv[1].endswith('.bin'):
        print(read(Path(sys.argv[1]).read_bytes()))
    else:
        p = int(sys.argv[1])
        print(*spawn(p), sep='\n')
        print("cover", close(p))
