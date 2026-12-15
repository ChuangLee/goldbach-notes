"""X52. Standard library. The first pass never asks whether an address is prime."""
import json
from math import isqrt, gcd
from collections import Counter, defaultdict
from fractions import Fraction as Q
from pathlib import Path


def rows(n):
    for a in range(3, isqrt(n)+1, 2):
        for b in range(a, (n-1)//a+1, 2):
            yield a, b, a*b


def pins(n):
    return {a for a in range(1, n, 2) if a*a <= n or n % a == 0}


def match(n, kind):
    if kind == "short":
        assert n % 4 == 0
        return [(a, a+2) for a in range(1, n, 4)]
    return [(a, n-a) for a in range(1, n//2+1, 2)]


def diagram(n, pairs):
    """Edges w_y=(c/d) w_x. Visit pinned components first, with zero data."""
    g = defaultdict(list)
    def join(x, y, c, d):
        g[x].append((y, c, d))
        g[y].append((x, d, c))
    for a, b, x in rows(n):
        join(b, x, a, 1)
    for x, y in pairs:
        join(x, y, -1, 1)
    fixed = pins(n)
    seen = set(fixed)
    todo = list(seen)
    while todo:
        for y, c, d in g[todo.pop()]:
            if y not in seen:
                seen.add(y)
                todo.append(y)
    for root in range(1, n, 2):
        if root in seen:
            continue
        value = {root: Q(1)}
        todo = [root]
        defect = 0
        while todo:
            x = todo.pop()
            for y, c, d in g[x]:
                z = value[x]*c/d
                if y not in value:
                    value[y] = z
                    todo.append(y)
                else:
                    defect = gcd(defect, abs((value[y]-z).numerator))
        assert not seen.intersection(value)
        seen.update(value)
        yield value, defect


def smith3(n, pairs, t=6):
    """Image ranks ker mod 3^j -> mod 3. Unit pivots then divide residual rows by 3."""
    fixed = pins(n)
    width = n//2 - len(fixed)
    mat = []
    def add(i, c, j, d):
        row = {}
        if i not in fixed:
            row[i] = c
        if j not in fixed:
            row[j] = row.get(j, 0) + d
        if row:
            mat.append(row)
    for a, b, x in rows(n):
        add(x, 1, b, -a)
    for i, j in pairs:
        add(i, 1, j, 1)
    ranks = []
    for e in range(t, 0, -1):
        m = 3**e
        piv = {}
        def reduce_row(row):
            todo = list(row.items())
            rem = {}
            while todo:
                x, c = todo.pop()
                if not c % m:
                    continue
                if x in piv:
                    todo.extend((j, -c*d % m) for j, d in piv[x].items())
                else:
                    rem[x] = (rem.get(x, 0) + c) % m
            return {x:c for x,c in rem.items() if c}
        rest = []
        for row in mat:
            row = reduce_row(row)
            k = next((x for x,c in row.items() if c % 3), None)
            if k is None:
                if row:
                    rest.append(row)
            else:
                inv = pow(row.pop(k), -1, m)
                piv[k] = {j:c*inv % m for j,c in row.items()}
        width -= len(piv)
        ranks.append(width)
        mat = [{j:c//3 for j,c in reduce_row(row).items()} for row in rest]
    return ranks


def primes(n):
    sieve = bytearray([1])*n
    sieve[:2] = b'\0\0'
    for p in range(2, isqrt(n)+1):
        if sieve[p]:
            sieve[p*p:n:p] = bytes((n-1-p*p)//p+1)
    return {x for x in range(3, n, 2) if sieve[x]}


def fake(n, P):
    # Two old product fibres of size two. Rewire only the matching.
    assert n % 4 == 0
    p, q = sorted(x for x in P if 5*x > n > 3*x)[:2]
    locked = {p, 3*p, q, 3*q}
    pool = set(range(1, n, 2)) - locked
    a = sorted(pool & P)
    b = sorted(pool - P)
    assert len(b) >= len(a)
    return [(p, 3*q), (q, 3*p)] + list(zip(a, b)) + list(zip(b[len(a)::2], b[len(a)+1::2]))


def inspect(n, kind="sum", lifts=False):
    pairs = match(n, kind)
    if kind == "fake":
        pairs = fake(n, primes(n))
    assert sorted({x for pair in pairs for x in pair}) == list(range(1, n, 2))
    assert len(pairs) == n//4+(n % 4 != 0)
    # Measurements on the full diagram, followed by an independent label audit.
    parts = list(diagram(n, pairs))
    levels = smith3(n, pairs) if lifts else []
    P = primes(n)
    assert P == set(range(3, n, 2)) - {x for _, _, x in rows(n)}
    gold = {(a,b) for a,b in pairs if a != b and a in P and b in P}
    mid = sum(3*min(a,b) > n for a,b in gold)
    wide = {min(a,b) for a,b in gold if 5*min(a,b) > n}
    out = dict(N=n, g=len(gold), central=mid, b=len(parts), r=0, pairless=0,
               two_next=0, by_size=Counter(), levels=levels)
    unusual = []
    true_pairs = {x:y for pair in gold for x,y in (pair,pair[::-1])}
    for vec, defect in parts:
        support = sorted(P.intersection(vec))
        v = len(support)
        inside = [p for p in support if p in true_pairs and p < true_pairs[p]]
        balanced = not defect
        out["r"] += balanced
        out["two_next"] += (defect % (2*(n & -n)) == 0)
        out["by_size"][v] += 1
        out["pairless"] += not inside
        if balanced:
            p = min(support, key=lambda p: abs(vec[p]))
            assert p in true_pairs and true_pairs[p] in vec
        if kind == "sum":
            assert defect % (n & -n) == 0
            assert balanced or 2*(2*v)**v >= n
            if v == 2:
                assert len(inside) == 1 and 3*inside[0] > n
        if not balanced or not inside or v >= 4:
            unusual.append(dict(atoms=support, pairs=inside, defect=defect, raw=sorted(vec)))
    if kind == "sum":
        assert mid == out["by_size"].get(2,0)
    assert mid <= out["r"] <= out["g"]
    if kind == "sum" and n % 3 == 0:
        assert mid == out["r"]
    if kind == "short":
        assert out["pairless"] == 0
    if levels:
        assert levels == sorted(levels, reverse=True) and levels[-1] >= out["r"]
        if n % 3 and n > 100:
            assert len(wide) == levels[0]
            def lift(p):
                y = n-3*p
                return 3*p > n or (y in P and (5*y > n or
                         (7*y > n and 25*y < 4*n and n-5*y in P)))
            assert levels[1] == sum(lift(p) for p in wide)
    return out, unusual


def main():
    plan = json.loads(Path("plan.json").read_text())
    totals = Counter()
    examples = {}
    cases = {}
    sample = []
    for n in range(10, 1602, 2):
        row, extra = inspect(n, lifts=True)
        for key in ("g", "central", "b", "r", "pairless", "two_next"):
            totals[key] += row[key]
        if n % 3 and n > 100:
            totals["wide_checks"] += 1
            for j, k in enumerate(row["levels"]):
                totals["level_%s_minus_r"%(j+1)] += k-row["r"]
                if k > row["r"]:
                    examples.setdefault("level_%s"%(j+1), row)
        if extra and (n in (50,82,108,202,320) or row["pairless"]):
            cases[n] = extra
        sample.append(row)
    transfer = {k:[inspect(n,k)[0] for n in plan[key]]
                for k,key in (("sum","new_N"),("short","external_N"))}
    f, e = inspect(400, "fake")
    assert f["g"] == f["r"] == 0 and f["pairless"] > 0
    for name, obj in [("checks",dict(totals=totals, examples=examples, audit=cases,
                                       transfer=transfer, fake=[f,e])),
                      ("sample",sample)]:
        with open(name+".json"+("l" if name == "sample" else ""), "w") as fp:
            if name == "sample":
                for r in obj:
                    print(json.dumps(r, separators=(",",":")), file=fp)
            else:
                print(json.dumps(obj, indent=1), file=fp)
    print(totals)
    print(f, e[:1])
    print(transfer["sum"][-1])


if __name__ == "__main__":
    main()
