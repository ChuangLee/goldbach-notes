"""Deterministic integer checks. Run with python3 -B experiments/X87/check.py."""
import json
from collections import Counter
from hashlib import sha256
from itertools import combinations, product
from math import gcd, isqrt, lcm, prod
from pathlib import Path
from sys import argv

from decoder import (compile_inverse, compile_plan, decode, formula, moments,
                     primes, public, readouts, tags)


def prime(n):
    return n >= 2 and all(n % i for i in range(2, isqrt(n)+1))


def domain(N, r):
    return [x for x in range(N//3+1, (2*N+2)//3)
            if x % 30 == r and gcd(N, x) == 1]


def witness(N, residue, positive, negative, squarefree):
    """Rebuild all observable coordinates directly from division."""
    r = isqrt(N)
    bags = []
    diffs = Counter()
    for sign, xs in ((1, positive), (-1, negative)):
        raw = []
        for x in xs:
            y = N-x
            assert N < 3*x < 2*N and gcd(N, x) == 1 and x % 30 == residue
            if squarefree:
                assert all(x % (d*d) and y % (d*d) for d in range(2, r+1))
            ds = tuple(d for d in range(2, r+1) if x % d == 0)
            es = tuple(-d for d in range(2, r+1) if y % d == 0)
            raw.append([x, y, ds, es])
            for k in range(4):
                for q in combinations(ds+es, k):
                    diffs[q] += sign
        bags.append(dict(rows=raw, pp=sum(prime(x) and prime(N-x) for x in xs)))
    assert len(set(positive+negative)) == len(positive+negative)
    third = sorted((q, v) for q, v in diffs.items() if v)
    assert third and all(len(q) == 3 for q, v in third)
    same = [Counter(row[j] for row in bags[0]["rows"]) ==
            Counter(row[j] for row in bags[1]["rows"]) for j in (2, 3)]
    return dict(N=N, R=r, x_mod_30=residue, bags=bags,
                same_whole_marginals=same, signed_cubics=third)


def squarefree_cube():
    a, b = [], []
    for i, j, k in product((0, 1), repeat=3):
        x = (137+30*i)*(149+30*j)*(151+30*k)
        (a if (i+j+k) % 2 == 0 else b).append(x)
    a.extend([2827543, 2800813, 2831383, 2798503, 2800033])
    b.extend([2901523, 3160603, 2961703, 2798713, 2798923])
    return witness(8394750, 13, a, b, True)


def minimal_cube():
    return witness(174030, 1, [58621, 70711, 64111, 61141],
                   [115351, 71641, 71431, 58171], False)


def peel(N, sides, rows, w):
    """Verify the dimension of the unresolved second-order target in this window."""
    T = {x: tags(s, sides) for x, s in rows.items()}
    steps = []
    while True:
        freq = Counter(q for ds in T.values() for q in combinations(ds, 2))
        gone = [x for x, ds in T.items() if any(
            freq[q] == 1 for q in combinations(ds, 2))]
        if not gone:
            break
        steps.append(len(gone))
        for x in gone:
            del T[x]
    heavy = sorted(x for x in T if max(rows[x]) > isqrt(N))
    cube = {prod(v) for v in product((137, 167), (149, 179), (151, 181))}
    assert set(heavy) == cube
    for bag in w["bags"]:
        for x, y, left, right in bag["rows"]:
            assert T[x] == left + right
    # Each of the 12 paired values singles out an edge. A connected graph
    # with the displayed alternating witness leaves one scalar.
    fixed = {heavy[0]}
    edges = set()
    for x in heavy:
        for q in combinations([a for a in T[x] if a > 0], 2):
            hits = tuple(z for z in heavy if all(a in T[z] for a in q))
            assert freq[q] == len(hits) == 2
            edges.add(hits)
    for _ in range(len(cube)):
        for u, v in edges:
            if u in fixed or v in fixed:
                fixed.update((u, v))
    assert len(edges) == 12 and fixed == cube
    # The rest is a two-dimensional divisibility table on m,n <= R.
    signed = Counter()
    for bag, sign in zip(w["bags"], (1, -1)):
        for x, *_ in bag["rows"]:
            if x not in cube:
                signed[rows[x]] += sign
    assert sum(abs(v) for v in signed.values()) == 10
    return dict(public=len(rows), deleted=steps, remaining=len(T), heavy=heavy,
                forced_edges=len(edges), min_bag_per_side=(len(heavy)+10)//2,
                allowed_pp_delta=[-2, 0, 2], nonzero_groups_after_cube=[
                    [s, v] for s, v in sorted(signed.items()) if v])


def audit(sides, rows, N, full, w=None):
    projection, steps = compile_plan(N, sides, rows, full=full)
    system = compile_inverse(sides, rows, projection, steps)
    queries = readouts(system)
    assert len(system) == len(queries) <= len(rows)
    assert all(len(q) <= 3 for q in queries)
    coeff = formula(system, lambda s: s == (1, 1))
    if w:
        for bag in w["bags"]:
            hist = Counter(rows[x] for x, *_ in bag["rows"])
            counts = moments(hist, sides, 3)
            out = decode(system, {q: counts[q] for q in queries})
            assert out == hist
            assert sum(counts[q]*c for q, c in coeff.items()) == bag["pp"]
    else:
        hist, expected = Counter(), Counter()
        for x, s in rows.items():
            value = (x*x + 13*x + N) % 11 - 5
            hist[s] += value
            expected[projection[s]] += value
        counts = moments(hist, sides, 3)
        assert decode(system, {q: counts[q] for q in queries}) == expected
        assert sum(counts[q]*c for q, c in coeff.items()) == expected[1, 1]
    # Price only the actual linear form for the empty/empty cell.
    encoded = json.dumps(sorted(coeff.items()), separators=(',', ':')).encode()
    return dict(queries=len(queries), target_queries=len(coeff),
                by_order=dict(sorted(Counter(len(q) for q in coeff).items())),
                l1=sum(abs(c) for c in coeff.values()),
                max_abs=max(map(abs, coeff.values()), default=0),
                formula_sha256=sha256(encoded).hexdigest())


def exact():
    total = 0
    for N in range(6, 601, 2):
        for full in (True, False):
            D = range(N//3+1, (2*N+2)//3) if full else range(1, N)
            sides, rows = public(N, D)
            for x, s in rows.items():
                for n, m in zip((x, N-x), s):
                    ds = tuple(d for d in range(2, isqrt(N)+1) if n % d == 0)
                    assert lcm(*ds) == m and sides[m].tags == ds
            audit(sides, rows, N, full)
            total += len(D)
    a = minimal_cube()
    b = squarefree_cube()
    assert a["same_whole_marginals"] == [True, True]
    assert a["signed_cubics"] == [((31, 61, -7), 1)]
    assert [bag["pp"] for bag in a["bags"]] == [0, 1]
    assert len(b["signed_cubics"]) == 11
    assert [bag["pp"] for bag in b["bags"]] == [0, 2]
    for w in (a, b):
        N = w["N"]
        sides, rows = public(N, domain(N, w["x_mod_30"]))
        ps = set(primes(isqrt(N)))
        def term(s):
            i, j = (sum(d in ps for d in sides[m].tags) for m in s)
            return (i*(i-1)//2)*j
        selected = w["signed_cubics"][0][0] if w is a else (137, 179, -17)
        w["added"] = dict(
            single_query=selected,
            single_hits=[x for x in rows if all((x if d > 0 else N-x) % d == 0
                                                for d in selected)],
            pooled_nonzero=sum(bool(term(s)) for s in rows.values()),
            pooled_total=sum(term(s) for s in rows.values()),
            pooled_bags=[sum(term(rows[x]) for x, *_ in bag["rows"]) for bag in w["bags"]])
        assert len(w["added"]["single_hits"]) == 1
        assert w["added"]["pooled_bags"] == ([1, 0] if w is a else [3, 0])
        w["price"] = audit(sides, rows, N, True, w)
        w["price"]["public"] = len(rows)
        if w is b:
            w["peel"] = peel(N, sides, rows, w)
    sides, rows = public(14, [3, 9])
    assert rows[3] == rows[9] and prime(3) and prime(11) and not prime(9)
    return dict(even_N=[6, 600, 2], plans=596, addresses=total,
                cubes=[a, b], endpoint_alias=[14, 3, 9])


if __name__ == "__main__":
    data = json.dumps(exact(), sort_keys=True, indent=1) + "\n"
    path = Path(__file__).with_name("checks.json")
    if argv[1:] == ["--write"]:
        path.write_text(data)
    elif argv[1:]:
        raise SystemExit("usage: check.py [--write]")
    else:
        assert data == path.read_text()
    print("X87 OK", [(w["N"], w["price"]) for w in json.loads(data)["cubes"]])
