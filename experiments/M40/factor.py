"""Routes obey r + m*s = N. Three paths, two possible cyclic orders."""
from collections import Counter, defaultdict
from math import gcd, isqrt, prod


def sieve(n):
    spf = list(range(n+1))
    for p in range(2, isqrt(n)+1):
        if spf[p] == p:
            for j in range(p*p, n+1, p):
                if spf[j] == j:
                    spf[j] = p
    return spf


def factors(x, spf):
    while x > 1:
        yield spf[x]
        x //= spf[x]


def graph(n, dense, spf):
    adj = {}
    for r in range(1 if dense else 3, n-1, 2):
        if not dense and (spf[r] != r or gcd(n, r) != 1):
            continue
        q = n-r
        if dense:
            choices = {1}
            for f in factors(q, spf):
                choices |= {u*f for u in choices}
        else:
            choices = set(factors(q, spf))
        adj[r] = sorted(choices-{q})
    rev = defaultdict(list)
    for r, row in adj.items():
        for s in row:
            rev[s].append(r)
    return adj, rev


def routes(n, ports, h, adj, rev):
    # Each p has a path to the source whose other two factors exclude p.
    u, v, w = ports
    jobs = [(u, n-h*v*w), (v, n-h*w*u), (w, n-h*u*v)]
    boundary = set(ports) | {b for a, b in jobs}
    dist = {}
    for a, b in jobs:
        d = {b: 0}
        queue = [b]
        for s in queue:
            for r in rev[s]:
                if r not in d and (r == a or r not in boundary):
                    d[r] = d[s]+1
                    queue.append(r)
        if a not in d:
            raise ValueError('unreachable end')
        dist[a] = d
    jobs.sort(key=lambda pair: -dist[pair[0]][pair[0]])

    def place(i, used, slack):
        if i == 3:
            return []
        a, b = jobs[i]
        d = dist[a]

        def walk(path):
            r = path[-1]
            if r == b:
                tail = place(i+1, used | set(path), slack)
                if tail is not None:
                    return [path]+tail
                return
            if len(path)+d[r] > d[a]+1+slack:
                return
            for s in sorted(adj[r], key=lambda y: (d.get(y, n), y)):
                if s in d and s not in used and s not in path:
                    ans = walk(path+[s])
                    if ans is not None:
                        return ans

        return walk([a])

    for slack in (0, 3, 10, 30):
        result = place(0, set(), slack)
        if result:
            return sorted(result, key=lambda path: ports.index(path[0]))
    raise ValueError('no disjoint routes')


def case(n, ports, h, dense=False):
    spf = sieve(n)
    adj, rev = graph(n, dense, spf)
    paths = routes(n, ports, h, adj, rev)
    cycle = sum(paths, [])
    assert len(cycle) == len(set(cycle))
    # Use the same shortest feeder forest on both sides.
    queue, seen = sorted(cycle), set(cycle)
    for s in queue:
        for r in rev[s]:
            if r not in seen:
                seen.add(r)
                queue.append(r)

    versions = []
    for direction in (1, 2):
        seq = sum([paths[direction*i % 3] for i in range(3)], [])
        arrows = dict(zip(seq, seq[1:]+seq[:1]))
        weights = {}
        for r, s in arrows.items():
            m, rem = divmod(n-r, s)
            assert not rem and m > 1 and s in adj[r]
            weights[r] = m
        tags = {r: sum(1 for _ in factors(m, spf)) for r, m in weights.items()}
        versions.append((arrows, weights, tags, [tags[r] % 2 for r in seq]))

    (a, ma, ta, x), (b, mb, tb, y) = versions
    assert Counter(a.values()) == Counter(b.values())
    assert sorted(ma.values()) == sorted(mb.values())
    assert ta == tb
    swaps = [[r, a[r], b[r], ma[r], mb[r]] for r in sorted(a) if a[r] != b[r]]
    assert len(swaps) == 3
    record = dict(n=n, dense=dense, ports=ports, h=h, paths=paths,
                  changes=swaps, same_tags=ta == tb, vertices=len(queue), ambient=len(adj),
                  period=len(cycle), product=str(prod(ma.values())))
    richer = tuple([int(t > 1) for t in z[2].values()] for z in versions)
    return record, (x, y), richer
