"""Exact finite group counts in COLOR (2), plus actual prime complements."""
from fractions import Fraction
from itertools import combinations
import json
from math import isqrt, gcd
from pathlib import Path


def case(q, d, E, center):
    g = q - 1
    H = {(1, 0)}
    agenda = [(1, 0)]
    while agenda:
        u, j = agenda.pop()
        for c in E:
            v = (u * c % q, (j + 1) % d)
            if v not in H:
                H.add(v)
                agenda.append(v)
    U = {u for u, j in H}
    V = {u for u, j in H if j == 0}
    raw = [[0] * d for _ in range(g)]
    for n in range(1, q):
        for u, j in H:
            if (n * u - center) % q:
                raw[n - 1][j] += 1
    total = sum(sum(row) for row in raw)
    assert total == len(H) * (g - 1)
    exact = (Fraction(sum(abs(sum(row) * g - total) for row in raw),
                      2 * total * g),
             Fraction(sum(abs(t * g * d - total) for row in raw for t in row),
                      2 * total * g * d),
             Fraction(sum(abs(t * d - sum(row)) for row in raw for t in row),
                      2 * total * d))
    prediction = (Fraction(g - len(U), g * (g - 1)),
                  Fraction(g - len(V), g * (g - 1)),
                  Fraction(len(U) - len(V), len(U) * (g - 1)))
    assert exact == prediction, (q, d, E, center, exact, prediction)
    return dict(q=q, d=d, E=E, center_mod_q=center, H=len(H), U=len(U),
                V=len(V), distances=[str(v) for v in exact])


def critical(q, d, E):
    # Compare the lifted direct table and the three classes in COLOR (11)
    # at a generic asymmetric rational vector of masses on the lifts.
    g, c0 = q - 1, E[0]
    generate = lambda c: c * pow(c0, -1, q) % q
    W = {1}
    while True:
        new = {u * generate(c) % q for u in W for c in E}
        if new == W:
            break
        W = new
    U = W.copy()
    while True:
        new = U | {u * c0 % q for u in U}
        if new == U:
            break
        U = new
    w, u = len(W), len(U)
    r = u // w
    e = r // gcd(r, d)
    A = Fraction(g, g - 1)
    lifts = [Fraction((j + 2) ** 2, e * e + 3) for j in range(e)]
    total = sum(lifts)
    for i in range(d):
        raw = {n: sum(A * weight * sum(n * pow(c0, i + d*j, q) * t % q != 1
                                     for t in W) / w
                      for j, weight in enumerate(lifts)) for n in range(1, q)}
        for b0, b1 in ((1, 1), (A, A * (1 - Fraction(1, u)))):
            left = sum(abs(v - (b1 if pow(n, -1, q) in U else b0))
                       for n, v in raw.items())
            right = ((g-u)*abs(A*total-b0) + (u-e*w)*abs(A*total-b1)
                     + w*sum(abs(A*(total-t/w)-b1) for t in lifts))
            assert left == right, (q,d,E,i,b0,left,right)
    return 2*d


def physical(N):
    factors = list(range(N + 1))
    for r in range(2, isqrt(N) + 1):
        if factors[r] == r:
            for k in range(r * r, N + 1, r):
                factors[k] = min(factors[k], r)
    hits = deleted = 0
    counterexample = None
    for p in range(11, N - 10):
        m = N - p
        if factors[p] != p or factors[m] <= 5:
            continue
        hits += 1
        n, B, sign = 1, 1, 1
        v = m
        while v > 1:
            r = factors[v]
            v //= r
            if 5 < r <= 1000 and r % 3 == 2:
                B *= r
                sign *= -1
            else:
                n *= r
        assert n * B == m and B % 3 == sign % 3
        if B > 1:
            deleted += 1
        if N % 3:
            assert (sign * n + N) % 3 == 0
        elif B > 1 and counterexample is None:
            counterexample = dict(p=p, m=m, n=n, B=B, sign=sign)
    return dict(N=N, rows=hits, deleted=deleted, counterexample=counterexample)


if __name__ == "__main__":
    sample, trials = [], 0
    for q in (3, 5, 7, 11):
        for d in (2, 3, 4, 5, 6, 9):
            for k in range(1, q):
                for E in combinations(range(1, q), k):
                    result = case(q, d, E, 1 + trials % (q - 1))
                    trials += 1
                    if d == 2 and (q == 3 or E == (2,)):
                        sample.append(result)
    critical_trials = sum(critical(q, d, E)
                          for q in (3, 5, 7, 11, 13, 17)
                          for E in ((2,), (1, 2), (q - 1,), (2, q-1), (2, 3, q-2))
                          if len(E) == len(set(E)) and all(0 < x < q for x in E)
                          for d in (2, 3, 4, 5, 6, 9, 11))
    data = dict(trials=trials, critical_trials=critical_trials, examples=sample,
                actual=[physical(n) for n in (10000, 10002, 100004)])
    assert data["actual"][1]["counterexample"]
    Path(__file__).with_name("color_check.json").write_text(
        json.dumps(data, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps(data, ensure_ascii=False))
