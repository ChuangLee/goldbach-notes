"""One AP table, several even queries. The AP builder has no target input."""
from fractions import Fraction
from math import isqrt, prod
import json
from triples import primes


def parameters(X):
    U = isqrt(X)
    A = primes(U)
    mu = [1]*(U+1)
    D = 1
    for a in range(2, U+1):
        if not A[a]:
            continue
        for t in range(a, U+1, a):
            mu[t] *= -1
        for t in range(a*a, U+1, a*a):
            mu[t] = 0
        if a != 2:
            power = a
            while 3*power*a <= X:
                power *= a
            D *= power
    return U, {d:mu[d] for d in range(1, U+1, 2) if mu[d]}, D


def prepare(X, P, k=4):
    U, mu, D = parameters(X)
    H = 2 * D * (2 + U.bit_length())
    bits = (2 * H * X**(2*k)).bit_length() + 12
    Q = 1 << bits
    # j=0..bits-1 stores the (j+1)st inverse power sum.
    S = {d:{} for d in mu}
    for p in P:
        assert p % 2 and X < 2*p <= 2*X
        inv = pow(p, -1, Q)
        powers = [inv]
        for _ in range(1, bits):
            powers.append((powers[-1]*inv) % Q)
        for d, rows in S.items():
            prev = rows.get(p % d)
            if prev is None:
                rows[p % d] = powers
            else:
                rows[p % d] = [a+b for a,b in zip(prev, powers)]
    info = dict(X=X, U=U, bits=bits, D_bits=D.bit_length(), AP_moduli=len(S),
                AP_classes=sum(len(r) for r in S.values()), P_len=len(P), cap=k)
    return (S, mu, D, H, bits), info


def query(X, state, N, k):
    S, mu, D, H, bits = state
    assert N % 2 == 0
    Q = 1 << bits
    row = [0]*bits
    for d, classes in S.items():
        for j, value in enumerate(classes.get(N % d, ())):
            row[j] += mu[d]*value
    t = 0
    for a in reversed(row):
        t = (t*N + a) % Q
    r = (-D*t) % Q
    lower = 0
    for g in range(k+1):
        candidate = Fraction(r,Q).limit_denominator(X**g)
        if abs(r*candidate.denominator-Q*candidate.numerator) <= H*candidate.denominator:
            break
        lower = g+1
    return r, lower


def check(X, state, N, P, A, k):
    r, lower = query(X, state, N, k)
    # Independent exact rational check, performed only after query().
    _, mu, D, H, bits = state
    assert all(X < 2*(N-p) <= 2*X for p in P)
    values = [N-p for p in P]
    val = D*sum((Fraction(sum(w for d,w in mu.items() if x%d == 0), x)
                 for x in values), Fraction(0))
    direct = [x for x in values if A[x]]
    assert val.denominator == prod(direct)
    assert r == (val.numerator * pow(val.denominator, -1, 1<<bits)) % (1<<bits)
    assert abs(val) <= H and lower <= len(direct)
    return dict(N=N, residue=str(r), lower=lower, direct=len(direct),
                denominator_bits=val.denominator.bit_length())


def block(X, k=4, omit=False):
    A = primes(X)
    P = [p for p in range(5*X//8+1, 7*X//8+1) if A[p]]
    center = 3*X//2
    if omit:
        P = [p for p in P if not A[center-p]]
    state, info = prepare(X, P, k)
    queries = [center] if omit else [center-12, center-2, center, center+6, center+18]
    return dict(info, omit=omit, tests=[check(X, state, n, P, A, k) for n in queries])


if __name__ == '__main__':
    print(json.dumps([block(512), block(2048), block(2048, omit=True), block(8192, k=12)], indent=2))
