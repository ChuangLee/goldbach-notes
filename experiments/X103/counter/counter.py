#!/usr/bin/env python3
"""Rebuild the orbit-probe tests. Python 3.11, standard library only."""
from collections import Counter
from itertools import combinations, product
from math import comb
import json


def mod_rank(rows, p):
    echelon = {}
    for row in rows:
        row = [x % p for x in row]
        for i in range(len(row)):
            x = row[i]
            if not x:
                continue
            if i not in echelon:
                inv = pow(x, -1, p)
                echelon[i] = [(a * inv) % p for a in row]
                break
            row = [(a - x * b) % p for a, b in zip(row, echelon[i])]
    return len(echelon)


def binary_add(echelon, row):
    while row:
        i = row.bit_length() - 1
        if i not in echelon:
            echelon[i] = row
            return
        row ^= echelon[i]


def prod_vectors(vectors):
    out = [1]
    for vector in vectors:
        out = [x*y for x in out for y in vector]
    return out


def verify_cyclic(q, kmax):
    # Dual coordinate classes in the v_1,...,v_{q-1} basis.
    def v(i):
        return [int(i == j)-int(i == 0) for j in range(1, q)]
    # Coordinates of the translated difference e_{i+g} - e_g in the d basis.
    def d(i, g):
        return [int((i+g) % q == j)-int(g == j) for j in range(1, q)]
    S = [(0,)]
    T = []
    out = []
    for k in range(1, kmax+1):
        D = (q-1)**k
        assert (len(S), len(T)) == ((D+q-1)//q, D//q)
        left = [prod_vectors(v((i+g) % q) for i in x) for x in S for g in range(q)]
        right = [prod_vectors(d(i, g) for i in x) for x in T for g in range(q)]
        for p in (2, 3, 5, 7):
            assert mod_rank(left, p) == D
            assert mod_rank(right, p) == q*len(T)
        out.append([k, len(S), len(T)])
        if k < kmax:
            U = set(product(range(1, q), repeat=k))
            Sprime = {x[:-1] + (1,) for x in S}
            S, T = ([x+(0,) for x in sorted(U-set(T))],
                    [(1,)+x for x in sorted(U-Sprime)])
    return out


def verify_2group(parts, kmax):
    # Elementary tests use products of cyclic 2-groups. Build invariant table by
    # one unknown per orbit representative (a_1,...,a_{k-1},0). Impose all
    # one-axis marginal constraints. Return a basis of orbit measurements.
    G = tuple(product(*(range(m) for m in parts)))
    q = len(G)
    diff = [[G.index(tuple((x-y) % m for x,y,m in zip(u,v,parts)))
             for v in G] for u in G]
    def orb(x):
        a = 0
        for i in x[:-1]:
            a = a*q + diff[i][x[-1]]
        return a
    out = []
    b = 0
    for k in range(1, kmax+1):
        M = {}
        for i in range(k):
            for t in product(range(q), repeat=k-1):
                row = 0
                for j in range(q):
                    row ^= 1 << orb(t[:i]+(j,)+t[i:])
                binary_add(M, row)
        cols = [a for a in range(q**(k-1)) if a not in M]
        new_b = len(cols)
        if k == 1:
            assert new_b == 1
            beta = None
        else:
            beta = new_b+b-(q-1)**(k-1)
            assert beta == comb(k-2+len(parts)-1, len(parts)-1)
        b = new_b
        out.append([k, b, beta])
        # Independent verification on the actual, unrestricted blind space.
        if (q-1)**k <= 4000:
            rows = {}
            basis = list(product(range(1, q), repeat=k))
            for a in cols:
                x = [(a//(q**i))%q for i in reversed(range(k-1))]+[0]
                for g in range(q):
                    idx = [[j] if j else range(1,q) for j in (diff[i][g] for i in x)]
                    row = 0
                    for t in product(*idx):
                        j = 0
                        for z in t:
                            j = j*(q-1)+z-1
                        row |= 1 << j
                    binary_add(rows, row)
            assert len(rows) == len(basis)
    return out


def verify_walsh():
    # Characters of C2 x C2 use two-bit integer labels. A 7 x 7 minor
    # has absolute value at most sqrt(7**7), strictly below 1009.
    p = 1009
    assert all(p % i for i in range(2, 32)) and p*p > 7**7
    cells = tuple(product(range(4), repeat=2))
    labels = [[(u,v) for u,v in product(range(1,4), repeat=2) if u^v^s]
              for s in range(4)]
    sizes = list(map(len, labels))
    assert sizes == [6, 7, 7, 7]
    mats = [[[(-1)**((a&u).bit_count()+(b&v).bit_count()) for u,v in L]
             for a,b in cells] for L in labels]
    def ranks(S):
        return [mod_rank((m[i] for i in S), p) for m in mats]
    stats = Counter()
    max_sum = -1
    best = None
    for S in combinations(range(len(cells)),7):
        r = ranks(S)
        stats['/'.join(map(str,[r[0]]+sorted(r[1:])))] += 1
        if sum(r) > max_sum:
            max_sum, best = sum(r), S
    assert sum(stats.values()) == 11440 and max_sum < 27
    eight = next(S for S in combinations(range(len(cells)), 8) if ranks(S)==sizes)
    return dict(sector_sizes=sizes, seven_histogram=dict(sorted(stats.items())),
                number_of_sevens=sum(stats.values()), max_rank_at_seven=max_sum,
                best_seven=[cells[i] for i in best], rank_profile=ranks(best),
                full_eight=[cells[i] for i in eight], prime=p)


if __name__ == '__main__':
    print(json.dumps(dict(
        cyclic_k_cover_pack={q:verify_cyclic(q,k) for q,k in [(2,12),(3,6),(4,4),(5,3),(6,3)]},
        binary_k_price_betti={str(parts): verify_2group(parts,k) for parts,k in
                              [((4,),6),((2,2),6),((8,),4),((4,2),4),((2,2,2),4),((8,2),3),((4,4),3)]},
        walsh=verify_walsh()), ensure_ascii=False, indent=2))
