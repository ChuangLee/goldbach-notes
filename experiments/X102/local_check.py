"""Finite groups in COLOR §§9–12. Integer arithmetic only."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt, prod
from pathlib import Path
import json


def units(M):
    return [v for v in range(1, M) if gcd(v, M) == 1]


def experiment(primes, E, d):
    M = prod(primes)
    G = units(M)
    T = [x for x in G if gcd(1 - x, M) == 1]
    H = {(1, 0)}
    agenda = [(1, 0)]
    while agenda:
        u, j = agenda.pop()
        for c in E:
            pair = (u * c % M, (j+1) % d)
            if pair not in H:
                H.add(pair)
                agenda.append(pair)
    U, V = {u for u, j in H}, {u for u, j in H if j == 0}
    rows = {x: [0]*d for x in G}
    for u, j in H:
        inv = pow(u, -1, M)
        for x in T:
            rows[x * inv % M][j] += 1
    norm = len(T) * len(H)
    assert sum(sum(row) for row in rows.values()) == norm
    success = Fraction(sum(max(row) for row in rows.values()), norm)
    marginal = len({sum(row) for row in rows.values()}) == 1
    joint = len({v for row in rows.values() for v in row}) == 1
    conditional = all(len(set(row)) == 1 for row in rows.values())
    assert marginal == (len(U) == len(G))
    assert joint == (len(V) == len(G))
    assert conditional == (U == V)
    assert (success == 1) == (d == 2 and M % 3 == 0 and
                              all(c % 3 == 2 for c in E))
    if d == 2 and marginal:
        expected = Fraction(1, 2)
        if U != V:
            conductor = [p for p in primes if any(
                u not in V and u % (M//p) == 1 % (M//p) for u in U)]
            expected += Fraction(1, 2 * prod(p-2 for p in conductor))
        assert success == expected, (M, E, d, success, expected)
    if d == 2 and E == (M-1,):
        error = prod(Fraction(p-3, p-2) for p in primes)/2
        assert success == 1-error
    return dict(M=M, E=E, d=d, U=len(U), V=len(V), marginal=marginal,
                full=joint, success=str(success))


def lift(M, k):
    G = units(M)
    tests = 0
    for X in (x for x in G if gcd(2-x, M) == 1):
        rows = [r+(X*pow(prod(r), -1, M) % M,) for r in product(G, repeat=k-1)]
        for h in range(k):
            for J in combinations(range(k), h):
                counts = Counter(tuple(r[j] for j in J) for r in rows)
                assert len(counts) == len(G)**h
                assert set(counts.values()) == {len(G)**(k-h-1)}
                tests += 1
    return tests


def physical(N, Z):
    # Use the compact band in §11 as a finite test for the exact mod-3 rule,
    # not for the asymptotic error in (16).
    factors = list(range(N+1))
    for r in range(2, isqrt(N)+1):
        if factors[r] == r:
            for v in range(r*r, N+1, r):
                factors[v] = min(factors[v], r)
    hits = Counter()
    examples = {}
    for p in range(N//5, 4*N//5):
        if factors[p] != p:
            continue
        m = N-p
        v, marks = m, []
        while v > 1 and factors[v] <= Z:
            r = factors[v]
            marks.append(r)
            v //= r
        k = len(marks)
        n, B = v, prod(marks)
        if not (1 <= k <= 2 and len(set(marks)) == k and gcd(B,N)==1):
            continue
        if not (Z**3 < B**4 <= 16*Z**3 and
                all(r%3 == 2 and r**8 > Z for r in marks)):
            continue
        omega_n = 0
        while v > 1:
            v //= factors[v]
            omega_n += 1
        assert (N + (-1)**k*n) % 3 == 0
        hits[(k, n%3, omega_n)] += 1
        examples.setdefault((k, omega_n), dict(N=N, p=p, n=n, B=B,
                            marks=marks, omega_n=omega_n))
    assert {t[0] for t in hits} == {1, 2}
    return dict(N=N, Z=Z, rows=sum(hits.values()),
                count_by_k_nmod3_OmegaN={str(k):v for k,v in hits.items()},
                examples=list(examples.values()))


if __name__ == '__main__':
    trials = 0
    examples = []
    for primes in ((3,), (5,), (3,5), (3,7), (5,7), (3,5,7), (5,7,11)):
        M = prod(primes)
        G = units(M)
        sets = {(M-1,), (1,), tuple(G), tuple(x for x in G if x%3==2)}
        for h in (1,2):
            sets.update(combinations(G[:min(7,len(G))], h))
        for E in sorted(sets - {()}):
            for d in (2,3,4,5):
                result = experiment(primes, E, d)
                trials += 1
                if d == 2 and E == (M-1,):
                    examples.append(result)
    data = dict(trials=trials, examples=examples,
                product_tests=sum(lift(M, k) for M in (3, 5, 9, 15, 20)
                                  for k in range(1,5)),
                physical=physical(1_000_006, 100))
    Path(__file__).with_name("local_check.json").write_text(
        json.dumps(data, indent=2) + "\n")
    print(json.dumps(data))
