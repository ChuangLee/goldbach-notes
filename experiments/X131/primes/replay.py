"""Finite tests for X131/primes. Python 3, no dependencies.

The large example uses one fixed, finite list of composite shifts.  The estimates
in RESULTS.md concern a different, unbounded sequence of sampling stages.
"""
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
from json import dumps
from math import isqrt, log1p
from random import Random


def sieve(limit):
    p = bytearray(b"\1") * (limit + 1)
    p[0:2] = b"\0\0"
    for r in range(2, isqrt(limit) + 1):
        if p[r]:
            p[r*r::r] = bytes(1 + (limit - r*r) // r)
    return p


def vector(n, primes):
    e = []
    for p in primes:
        power = 0
        while n % p == 0:
            power += 1
            n //= p
        e.append(power)
    assert n == 1
    return tuple(e)


def independent(C, vectors):
    # Fraction-free elimination over Q. A congruence test could miss a pivot.
    rows = {}
    for c in C:
        v = vectors[c]
        for j in range(len(v)):
            if not v[j]:
                continue
            if j not in rows:
                rows[j] = v
                break
            w = rows[j]
            v = tuple(w[j]*x - v[j]*y for x, y in zip(v, w))
        else:
            return False
    return True


def monoid(C, limit):
    result = {1}
    for v in range(1, limit + 1):
        if v in result:
            result.update(c*v for c in C if c*v <= limit)
    return sorted(result)


def deleting(A, n):
    return {a for a in A if 2*a >= n and n-a in A}


def extremum():
    limit = 18
    table = sieve(limit)
    primes = {i for i in range(2, limit+1) if table[i]}
    vectors = {i: vector(i, sorted(primes)) for i in range(1, limit+1)}
    summaries = []
    for A in [primes, (primes - {7}) | {14}, (primes - {3, 5}) | {6, 15}]:
        atoms = monoid(A, limit)[1:]
        N = range(5, limit+3)
        best = {}
        for n in N:
            D = deleting(A, n)
            best[n] = monoid((A-D) | {2*a for a in D}, limit)
            if A == primes:
                mask = [i for i in range(1, limit+1)
                        if vectors[i][0] >= sum(vectors[i][j]
                                               for j, p in enumerate(sorted(primes)) if p in D)]
                assert mask == best[n]
        independent_sets, accepted = 0, 0
        attained = set()
        for k in range(len(primes)+1):
            for C in combinations(atoms, k):
                if not independent(C, vectors):
                    continue
                independent_sets += 1
                products = monoid(C, limit)
                present = {a+b for a, b in combinations_with_replacement(C, 2)}
                for n in N:
                    if n in present:
                        continue
                    accepted += 1
                    # Sorted order domination is equivalent to all prefix inequalities.
                    assert len(products) <= len(best[n])
                    assert all(x >= y for x, y in zip(products, best[n]))
                    if products == best[n]:
                        attained.add(n)
        assert attained == set(N)
        summaries.append(dict(A=sorted(A), limit=limit, independent_sets=independent_sets,
                              accepted_pairs=accepted, n_attained=sorted(attained)))
    return summaries


def boundary():
    P = {2, 3, 5, 7, 11, 13, 17, 19}
    D = deleting(P, 10)
    B = (P-D) | {2*q for q in D}
    def sums(C):
        return {a+b for a in C for b in C if a+b <= 20 and (a+b) % 2 == 0}
    assert sorted(sums(P)-sums(B)) == [8, 10, 18]
    # N\{3} is multiplicatively closed.  Its irreducibles fail independence.
    H = set(range(1, 37)) - {3}
    irreducibles = (H - {1}) - {a*b for a in H-{1} for b in H-{1}}
    assert 6 not in sums(irreducibles)
    assert {2, 6, 9} <= irreducibles and 6*6 == 2*2*9
    usual = monoid((P-{3}) | {6}, 9)
    assert len(usual) < len([n for n in H if n <= 9])
    return dict(no_backups=dict(target=10, removed=sorted(D), lost_even_up_to_20=sorted(sums(P)-sums(B))),
                dependent=dict(target=6, irreducibles_up_to_36=sorted(irreducibles),
                               relation=[[6, 6], [2, 2, 9]], unrestricted_at_9=8,
                               free_maximum_at_9=len(usual)))


def shifts(X, primes):
    rng = Random(131)
    taken, sums, pairs = set(), set(), []
    for _ in range(500000):
        k = rng.choice([4, 6, 8, 10, 12, 16, 14, 18, 24, 5])
        q = rng.randrange(X // k + 1, 2*X // k)
        if not primes[q]:
            continue
        d = k*q
        if q in taken or d in taken or any(z+q in sums or z+d in sums for z in taken):
            continue
        more = {d+q, d+d, q+q}
        for y in (d, q):
            more.update(y+z for z in taken)
        if len(more) != 2*len(taken)+3 or not more.isdisjoint(sums):
            continue
        taken.update([d, q])
        sums.update(more)
        pairs.append((d, q))
    # Independent check on the entire list, including mixed sums d+q'.
    assert len(taken) == 2*len(pairs)
    assert all(X <= d < 2*X and d % q == 0 and 2 < d//q < q and primes[q]
               for d, q in pairs)
    assert len({a+b for a, b in combinations_with_replacement(taken, 2)}) == len(taken)*(len(taken)+1)//2
    return pairs


def bits(tab):
    return int(bytes(tab).translate(bytes.maketrans(b"\0\1", b"01"))[::-1], 2)


def case(S, P, A, E):
    upper = len(A)-1
    low = (min(E)+1)//2
    D = set()
    by_target = []
    for n in E:
        if n % 2 == 0:
            endpoints = {a for a in range((n+1)//2, n-1) if A[a] and A[n-a]}
        else:
            # One endpoint must be even. A contains just 2 and the even shifts.
            endpoints = {max(a, n-a) for a in [2, *S]
                         if a % 2 == 0 and 1 < n-a and A[n-a]}
        assert endpoints
        by_target.append([n, len(endpoints), int(n % 2 == 0 and A[n//2])])
        D.update(endpoints)
    assert min(D) >= low
    # E is nonempty. For a singleton every b >= N/2 is doubled.
    def replacement(a):
        b = a*2
        while b < max(E):
            b *= 2
        return b
    new = {replacement(a) for a in D}
    assert len(new) == len(D) and min(new) >= max(E)
    assert all(b > upper or not A[b] for b in new)
    kept = P[:]
    for a in D:
        kept[a] = 0
    v = bits(kept)
    mask = (1 << (upper+1)) - (1 << low)
    expected = sum(1 << n for n in E)
    for d in S:
        if d not in D:
            mask &= ~(v << d)
    remaining = mask.bit_count()
    # Add true-prime shifts, stopping as soon as every requested witness exists.
    used = 0
    for p in range(2, 20000):
        if not kept[p]:
            continue
        used += 1
        mask &= ~(v << p)
        if mask == expected:
            break
    assert mask & expected == expected
    residual = mask ^ expected
    unresolved = []
    lost = list(E)
    gained = []
    if residual:
        after = A[:]
        for a in D:
            after[a] = 0
        survivors = after[:]
        for a in new:
            if a <= upper:
                after[a] = 1

        def witness(table, m):
            return next(([a, m-a] for a in range(2, m//2+1)
                         if table[a] and table[m-a]), None)
        while residual:
            point = residual & -residual
            residual -= point
            m = point.bit_length()-1
            old, updated = witness(A, m), witness(after, m)
            unresolved.append([m, old, witness(survivors, m), updated])
            if old and not updated:
                lost.append(m)
            elif updated and not old:
                gained.append(m)
    # No missing sum below low can change, as no atom there changes.
    # No sum in E is generated, by the disjoint-pair deletion and b >= max(E).
    assert sorted(lost) == sorted(E) and gained == []
    return dict(target_count_diagonal=by_target, modified=len(D),
                changed_interval=[min(D), max(new)], checked_interval=[low, upper],
                uncovered_after_shifts=remaining, extra_prime_shifts=used,
                lost_sums_through_upper=sorted(lost), new_sums_through_upper=gained,
                additional_checks=unresolved,
                loss_negative_log_density_ratio=round(
                    sum(log1p(-1/b) for b in sorted(new)) -
                    sum(log1p(-1/a) for a in sorted(D)), 12),
                deleted_sha256=sha256(",".join(map(str, sorted(D))).encode()).hexdigest())


def finite_example():
    X = 2**22
    upper = 8*X
    P = sieve(upper)
    pairs = shifts(X, P)
    S = sorted(d for d, q in pairs)
    for _, q in pairs:
        P[q] = 0
    A = P[:]
    for d in S:
        A[d] = 1
    tests = [[5*X+2], [5*X+3], [4*X+1, 4*X+2, 4*X+3], [3*X+2, 7*X+6]]
    fresh = [[7*X//2+4, 7*X//2+5], [2*S[-1]]]
    return dict(X=X, upper=upper, shifts=len(S), even_shifts=sum(d % 2 == 0 for d in S),
                d_and_pivot=pairs, cases=[case(S, P, A, E) for E in tests],
                transfer=[case(S, P, A, E) for E in fresh])


if __name__ == "__main__":
    print(dumps(dict(boundary=boundary(), extremum=extremum(), example=finite_example()),
                sort_keys=True, separators=(",", ":")))
