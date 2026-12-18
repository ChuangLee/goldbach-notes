"""Cross-check the same adjacent-integer ledger on four switch settings."""
from collections import Counter
import hashlib
import json
from math import isqrt
from pathlib import Path
import sys

from replay import largest_factors, root8
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from moves import freeze


def reverse_moves(X, z, V, P, menu, L, W):
    tags = {}
    for i, t in enumerate(menu):
        for r in sorted(V):
            q = t-r
            if r > q or q not in V:
                continue
            v = r if r not in P and q in P else q
            tags[v] = tags.get(v, 0) | 1 << i
    used, swap, load = set(), {}, Counter()
    for v in sorted(tags):
        start, end = (z*z+1, X//4) if v < X//4 else (X//4, X+1)
        idx = min((v-start)//L, (end-start)//L-1)
        lo = start + idx*L
        hi = end if lo+2*L > end else lo+L
        candidates = [a for a in range(lo+(v-lo)%W, hi, W) if a not in V and a not in used
                      and all(2*a != t and t-a not in V and t-a not in used for t in menu)]
        def hits(a):
            d = a-v
            return [d]+[2*d if t == 2*v else d+swap[t-v]-(t-v)
                        for t in menu if 2*v == t or t-v in swap]
        assert candidates, (v, lo)
        a = min(candidates, key=lambda a: (sum(load[d] for d in hits(a)), abs(v-a), a))
        load.update(hits(a))
        used.add(a)
        swap[v] = a
    return tags, swap


def run(X, z, menu, L=1104, W=6):
    Y, limit = isqrt(isqrt(X**5)), root8(X**7)
    assert 4*limit < X and 16*(2*Y+1) < X*X
    f = largest_factors(2*Y+1)
    count, degree = 0, Counter()
    digest = hashlib.sha256()
    for x in range(Y+1, 2*Y+1):
        if f[x] <= limit and f[x+1] <= X:
            count += 1
            digest.update(f"{x} {x+1}\n".encode("ascii"))
            if 4*f[x+1] >= X:
                degree[f[x+1]] += 1
    V, tags, swap, _, _ = freeze(X, z, menu, L, W, True)
    P = {p for p in V if f[p] == p}
    alt_tags, alt_swap = reverse_moves(X, z, V, P, menu, L, W)
    composites = V-P
    private, records = [], []
    for i, t in enumerate(menu):
        pairs = []
        for r in range(t//8+1, t//5+1):
            q = t-r
            if r not in composites or q not in P:
                continue
            if any(s != t and (s-r in V or s-q in V) for s in menu):
                continue
            small, n = [], r
            while n > 1:
                if f[n] <= z*z:
                    small.append(f[n])
                n //= f[n]
            if len(small) != 1:
                continue
            assert z < small[0] and tags[q] == 1 << i and alt_tags[r] == 1 << i
            assert q not in alt_tags and q not in alt_swap and degree[q]
            pairs.append((r, q, small[0]))
        assert pairs
        group = {q for r, q, ell in pairs}
        assert all(not group.intersection(other) for other in private)
        private.append(group)
        records.append(dict(t=t, n=len(group), example=pairs[0],
                            ledger_loss=sum(degree[q] for q in group)))
    states, lost = [], []
    for mask in range(1 << len(menu)):
        U = [t for i, t in enumerate(menu) if mask >> i & 1]
        Q = {v for t in U for v in V if t-v in V}
        selected = {v for v in tags if tags[v] & mask}
        true = {v for v in selected if v in P and any(t <= 2*v and t-v in P for t in U)}
        reverse = {v for v in alt_tags if alt_tags[v] & mask}
        active = set().union(*(group for i, group in enumerate(private) if mask >> i & 1))
        assert active <= selected and active.isdisjoint(reverse)
        assert P & reverse == true
        for rules, moved in ((swap, selected), (alt_swap, reverse)):
            assert all((v-rules[v]) % W == 0 and abs(v-rules[v]) <= 2*L for v in moved)
            assert all(v > z*z and rules[v] > z*z for v in moved)
            for B in (P, V):
                result = {rules[v] if v in moved else v for v in B}
                assert len(result) == len(B)
                assert all(t-v not in result for t in U for v in result)
                if B is P:
                    assert not any(4*v < X for v in P ^ result)
                    assert all(5*f[a] <= X for a in result-P)
        lost.append(P & selected)
        states.append(dict(mask=mask, Q_both_ends=len(Q), blind_lost=len(P & selected),
                           blind_rows=sum(degree[v] for v in P & selected),
                           reverse_lost=len(true), reverse_rows=sum(degree[v] for v in true),
                           private_blind=len(active), private_reverse=len(active & reverse)))
    distances = [[sum(degree[p] for p in a ^ b) for b in lost] for a in lost]
    return dict(X=X, z=z, Y=Y, limit=limit, L=L, W=W, menu=menu, rows=count,
                ledger_sha256=digest.hexdigest(), private=records, states=states,
                distances=distances)


if __name__ == "__main__":
    result = run(180000, 29, [144002, 144004])
    blob = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if sys.argv[1:] == ["--check"]:
        assert blob == Path(__file__).with_name("menu.json").read_text()
        print("OK")
    else:
        print(blob, end="")
