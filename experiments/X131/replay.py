"""X131. Real integer addresses. Prints one JSON file on stdout. Python 3.9+."""
from itertools import combinations
from math import isqrt
import json

LIMIT = 5_000_000
bits = bytearray(b"\1") * (LIMIT + 1)
bits[:2] = bytes(2)
for v in range(2, isqrt(LIMIT) + 1):
    if bits[v]:
        bits[v*v::v] = bytes((LIMIT - v*v) // v + 1)
primes = [v for v in range(LIMIT + 1) if bits[v]]


def prime(n):
    assert n <= LIMIT
    return n >= 2 and bits[n] == 1


def partners(n, cap):
    """Primes p<=cap with n-p prime. No lower cutoff on n-p other than 2."""
    out = []
    for p in primes:
        if p > cap:
            break
        if prime(n - p):
            out.append(p)
    return out


def subsets(a):
    for mask in range(1 << len(a)):
        yield mask, [v for i, v in enumerate(a) if (mask >> i) & 1]


def rank_tests():
    out = []
    for rows in [[(13, [7, 11])], [(5, [3]), (29, [17, 23])]]:
        wanted = [(p, r) for p, slots in rows for r in slots]
        for p, r in wanted:
            assert prime(p) and prime(r) and p / 2 < r < .9 * p
        records = {}
        for q in primes:
            if q <= 10 * max(p for p, slots in rows):
                continue
            actual = {p: partners(p + q, p-1) for p, slots in rows}
            if any(set(actual[p]) - set(slots) for p, slots in rows):
                continue
            mask = sum((1 << i) for i, (p, r) in enumerate(wanted) if r in actual[p])
            records.setdefault(mask, dict(q=q, earlier=actual))
            if len(records) == 1 << len(wanted):
                break
        for mask, desired in subsets(wanted):
            for p, slots in rows:
                assert records[mask]["earlier"][p] == [r for s, r in desired if p == s]
        out.append(dict(rows=rows, columns=[records[k] for k in sorted(records)]))
    seq = [5, 11, 23, 113, 197]
    assert all(map(prime, seq))
    ranks = [[p, q, 1 + len(partners(p + q, p-1))] for p, q in combinations(seq, 2)]
    assert len({p + q for p, q, r in ranks}) == len(ranks)
    cycle = [5, 23, 197, 11, 113]
    edges = {tuple(sorted((p, q))) for p, q in zip(cycle, cycle[1:] + cycle[:1])}
    assert {(p, q) for p, q, rank in ranks if rank == 1} == edges
    return dict(columns=out, induced_cycle=cycle, ranks=ranks)


def center_test():
    offsets = [3, 5, 11]
    j = 30
    shifts = {}
    for t in range(2, j + 1, 2):
        mask = sum(1 << i for i, a in enumerate(offsets) if prime(t-a))
        shifts.setdefault(mask, t)
    assert len(shifts) == 8
    centers = {}
    for n in range(1000, LIMIT - 2*j, 2):
        if any(bits[n - 2*j:n]):
            continue
        if bits[n:n+2*j+1].count(1) != sum(bits[n+a] for a in offsets):
            continue
        mask = sum(1 << i for i, a in enumerate(offsets) if prime(n+a))
        centers.setdefault(mask, n)
        if len(centers) == 8:
            break
    records = []
    for mask, active in subsets(offsets):
        n = centers[mask]
        assert [d for d in range(-2*j, 2*j + 1) if prime(n+d)] == active
        assert partners(n, j) == []
        # All shifts, odd included. The negative and unrequested ones are holdouts.
        for t in range(-j, j + 1):
            assert partners(n+t, j) == sorted(t-a for a in active if prime(t-a))
        row = []
        for u, chosen in subsets(offsets):
            t = shifts[u]
            small = partners(n+t, j)
            assert small == sorted(t-a for a in active if a in chosen)
            row.append(small)
        # Exact totals for all even neighbors, counting unordered pairs with repeats.
        totals = [len(partners(n+t, (n+t)//2)) for t in range(-j, j+1, 2)]
        assert min(totals) > 0
        # First fixed cutoff at the center whose enlargement can see any witness.
        first = next(p for p in primes if prime(n-p))
        assert first > j
        records.append(dict(mask=mask, n=n, active=active, small=row, first=first,
                            totals_from_minus_j_to_j=totals))
    # Keep both row and column margins. Miswire two addresses in the predicted table.
    sizes = [[len(v) for v in record["small"]] for record in records]
    permutation = [0, 2, 1, 3, 4, 6, 5, 7]
    fake = [sizes[i] for i in permutation]
    assert list(map(sum, sizes)) == list(map(sum, fake))
    assert list(map(sum, zip(*sizes))) == list(map(sum, zip(*fake)))
    errors = [[i, k] for i in range(8) for k in range(8) if sizes[i][k] != fake[i][k]]
    assert errors
    # Training information limited to the three singletons. Audit the other five.
    for i, row in enumerate(sizes):
        for u in range(8):
            assert row[u] == sum(row[k] for k in (1, 2, 4) if k & u)
    return dict(offsets=offsets, j=j, shifts=[shifts[k] for k in range(8)],
                records=records, singleton_queries=[1, 2, 4], other_masks=[0, 3, 5, 6, 7],
                counts=sizes, miswired_row_indices=permutation, miswired_errors=errors,
                shifts_checked=len(records)*(2*j+1), even_totals=len(records)*(j+1))


if __name__ == "__main__":
    print(json.dumps(dict(limit=LIMIT, rank=rank_tests(), center=center_test()),
                     ensure_ascii=False, separators=(",", ":")))
