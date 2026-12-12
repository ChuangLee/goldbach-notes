"""Exact q-expansion, finite-field, polynomial-grid and counting checks."""
from fractions import Fraction
from itertools import product
import json
from math import isqrt
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent


def eliminate(rows, columns):
    a = [[Fraction(x) for x in row] for row in rows]
    r = 0
    for j in range(columns):
        pivot = next((i for i in range(r, len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        a[r] = [x / a[r][j] for x in a[r]]
        for i, row in enumerate(a):
            if i != r and row[j]:
                a[i] = [x - row[j] * y for x, y in zip(row, a[r])]
        r += 1
    return r, a


def modular_form():
    limit = 512
    powers = list(range(1, 12, 2))
    sigma = {}
    for r in powers:
        sums = [0] * (limit + 1)
        for d in range(1, limit + 1):
            value = d**r
            for n in range(d, limit+1, d):
                sums[n] += value
        sigma[r] = sums
    # Delta = q prod(1-q^d)^24. Its logarithmic derivative is E2.
    tau = [0, 1]
    for n in range(2, limit+1):
        v = -24 * sum(sigma[1][k] * tau[n-k] for k in range(1, n))
        assert v % (n-1) == 0
        tau.append(v // (n-1))
    h = [0] * (limit+1)
    for d in range(2, limit+1):
        for e in range(2, limit//d+1):
            h[d*e] += d*(d*d-1)*(e*e-1)
    assert all(h[n] == (n*n-n+1)*sigma[1][n] - sigma[3][n] for n in range(1, limit+1))
    convolution = [sum(h[a]*h[n-a] for a in range(1, n)) for n in range(limit+1)]
    labels = [(r, j) for r in powers for j in range((12-r-1)//2+1)]

    def coefficients(n):
        return [n**j*sigma[r][n] for r, j in labels] + [tau[n]]

    dimension = len(labels) + 1
    a = [coefficients(n) + [840*convolution[n]] for n in range(1, dimension+1)]
    rank, reduced = eliminate(a, dimension)
    assert rank == dimension == 22
    solution = [row[-1] for row in reduced]
    assert all(w.denominator == 1 for w in solution)
    for n in range(1, limit+1):
        assert sum(c*w for c, w in zip(coefficients(n), solution)) == 840*convolution[n]
    polys = {r: [int(solution[i]) for i, pair in enumerate(labels) if pair[0] == r] for r in powers}
    return dict(rank=rank, positive_indices_checked=limit, polynomials=polys,
                delta=int(solution[-1]), coefficient_at_8=840*convolution[8])


def monics(degree, p):
    return [v + (1,) for v in product(range(p), repeat=degree)]


def polynomial_product(a, b, p):
    out = [0] * (len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] = (out[i+j] + x*y) % p
    return tuple(out)


def irreducibles(degree, p):
    reducible = set()
    for k in range(1, degree//2 + 1):
        for a in monics(k, p):
            reducible.update(polynomial_product(a, b, p) for b in monics(degree-k, p))
    return set(monics(degree, p)) - reducible


def function_fields():
    counts = {}
    for p in (3, 5):
        small, large = irreducibles(p-1, p), irreducibles(p, p)
        values = []
        for constant in (0, 1):
            target = [constant, -1] + [0]*(p-2) + [1]
            count = sum(tuple((x-y) % p for x, y in zip(target, a+(0,))) in large for a in small)
            assert count % p == 0
            values.append(count)
        counts[str(p)] = values
    assert counts == {"3": [3, 0], "5": [85, 15]}
    return counts


def grid():
    examples = []
    for A, N in [([3], 6), ([3, 5, 7], 10), ([3, 5, 7, 11], 12),
                 ([3, 5, 7, 11], 22), ([3, 5, 7, 11], 20)]:
        m = len(A)
        r = sum(N-a in A for a in A)
        for degree in range(2*m-1):
            monomials = [(i, j) for i in range(m) for j in range(m) if i+j <= degree]
            rows = [[a**i * b**j for i, j in monomials]
                    for a in A for b in A if a+b != N]
            rank, _ = eliminate(rows, len(monomials))
            if rank < len(monomials):
                break
        else:
            degree = None
        assert degree == (2*m-r-1 if r else None)
        examples.append(dict(A=A, N=N, R=r, degree=degree))
    return examples


def square_convolution(bits):
    # Exact transform in Z/p, keeping forward output in bit-reversed order.
    p = 998244353
    n = 1 << (2*len(bits)-2).bit_length()
    assert (p-1) % n == 0 and len(bits) < p
    a = np.zeros(n, dtype=np.int64)
    a[:len(bits)] = bits
    root = pow(3, (p-1)//n, p)
    for inverse in (False, True):
        omega = pow(root, -1, p) if inverse else root
        roots = np.ones(n//2, dtype=np.int64)
        width = 1
        while width < len(roots):
            roots[width:2*width] = roots[:width] * pow(omega, width, p) % p
            width *= 2
        half = 1 if inverse else n//2
        while 1 <= half < n:
            blocks = a.reshape(-1, 2*half)
            left, right = blocks[:, :half], blocks[:, half:]
            twiddle = roots[::n//(2*half)]
            if inverse:
                v = right * twiddle % p
                right[:] = (left-v) % p
                left[:] = (left+v) % p
                half *= 2
            else:
                v = (left-right) % p
                left[:] = (left+right) % p
                right[:] = v * twiddle % p
                half //= 2
        if not inverse:
            a = a*a % p
    return a * pow(n, -1, p) % p


def counts():
    limit = 10**6
    primes = np.ones(limit+1, dtype=bool)
    primes[:2] = False
    for d in range(2, isqrt(limit)+1):
        if primes[d]:
            primes[d*d::d] = False
    conv = square_convolution(primes[1:limit:2])
    target = np.arange(4, limit+1, 2)
    ordered = conv[target//2-1]
    ordered[0] += 1  # 2+2
    diagonal = primes[target//2]
    assert np.all((ordered+diagonal) % 2 == 0)
    g = (ordered+diagonal)//2
    with np.load(HERE.parent / "T14-exact/targets.npz") as old:
        assert np.array_equal(old["g"], g) and np.array_equal(old["R"], ordered)
    assert np.all(g > 0)
    for modulus in range(2, 65):
        assert len(np.unique(g % modulus)) == modulus
        assert len(np.unique(target[g % modulus == 0] % 120)) == 60
    tau = [sum(n % d == 0 for d in range(1, n+1)) for n in range(257)]
    tested = 0
    for n in range(4, 257, 2):
        for modulus in (2, 3, 5, 6, 11, 257):
            colors = sum(pow(modulus, tau[a]+tau[n-a]-4) for a in range(2, n//2+1))
            assert colors % modulus == int(g[(n-4)//2]) % modulus
            tested += 1
    return dict(targets=len(target), moduli=63, residue_classes=60, parity_even=int(sum(g % 2 == 0)),
                parity_odd=int(sum(g % 2 == 1)), color_checks=tested)


if __name__ == "__main__":
    result = dict(detector=modular_form(), fields=function_fields(), grid=grid(), counts=counts())
    (HERE / "identities.json").write_text(json.dumps(result, indent=2) + "\n")
