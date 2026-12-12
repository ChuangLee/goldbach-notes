"""Independent finite checks for R3. Run with Python 3 and NumPy."""

import csv
import math
import random
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
SEED = 20261209


def factor(n):
    """Trial division, with multiplicity."""
    ps = []
    d = 2
    while d * d <= n:
        while n % d == 0:
            ps.append(d)
            n //= d
        d = 3 if d == 2 else d + 2
    if n > 1:
        ps.append(n)
    return ps


def mu(n):
    ps = factor(n)
    return 0 if len(set(ps)) < len(ps) else (-1) ** len(ps)


def divisors(n):
    return sorted(d for d in range(1, n + 1) if n % d == 0)


def test_sidon():
    total = 0
    for s in (3, 5, 7, 11):
        points = [2 * (2*s*i + (i*i % s)) for i in range(s)]
        for size in range(1, s + 1):
            for subset in combinations(points, size):
                counts = Counter(x+y for x, y in product(subset, repeat=2))
                assert len(counts) == size * (size+1) // 2
                assert sum(n*n for n in counts.values()) == 2*size**2 - size
                total += 1
    print("Sidon: all", total, "nonempty subsets at s=3,5,7,11")

    # Inspect the signed-digit counting step in the second T6 construction.
    # This small box tests the injection, not its asymptotic probability bound.
    s, d, r, k, length = 11, 2, 4, 2, 33
    digits = {sum(x*s**j for j, x in enumerate(xs)): xs
              for xs in product(range(d), repeat=r)}
    for step in (1, 2, s, 2*s, s*s):
        hits = [j for j in range(length) if step*j in digits]
        valuation, unit = 0, step
        while unit % s == 0:
            valuation, unit = valuation+1, unit//s
        power, u = 1, 0
        while power < 2*k*length+1:
            power *= s
            u += 1
        offsets = {}
        origin = hits[-1]
        for js in product(hits, repeat=k):
            w = sum(js) - k*origin
            diff = [sum(digits[step*j][i] - digits[step*origin][i] for j in js)
                    for i in range(r)] + [0]*u
            assert all(x == 0 for x in diff[:valuation])
            truncated = tuple(diff[valuation:valuation+u])
            assert sum(x*s**i for i,x in enumerate(truncated)) % power == unit*w % power
            assert offsets.setdefault(truncated, w) == w
        assert len(set(offsets.values())) <= (2*k*d+1)**u
    print("T6 digit boxes: five steps, including multiples of s and s^2")


def test_atoms():
    for n in (60, 84, 120, 420):
        support = {i for i in range(2, n) if len(set(factor(i))) == 1}
        assert n//2 not in support
        for kind in ("gold", "twins"):
            # Multipliers of Lambda(i) in each atom. The truth has multiplier 1.
            atoms = [{}, {}]
            for i in support:
                if kind == "twins":
                    val = 2 * ((i//2) % 2)
                elif n-i in support:
                    val = 2 * (2*i < n)
                else:
                    val = 1
                atoms[0][i], atoms[1][i] = val, 2-val
                assert atoms[0][i] + atoms[1][i] == 2
            for i in support:
                j = n-i if kind == "gold" else i+2
                assert all(atom[i]*atom.get(j, 0) == 0 for atom in atoms)
    assert factor(49) == [7, 7]  # At N=98 a fixed true mean forces a positive diagonal.
    print("Two atoms: 4 loop-free targets, Goldbach and twins")
    # Two pitfalls if the C2/C7 formulas lose their qualifications.
    assert 5*math.log(2)+3*math.log(3) > (59).bit_length()
    X = 65
    with localcontext() as ctx:
        ctx.prec = 50
        mixed = sum(Decimal(factor(i)[0]).ln() * mu(X+1-i)
                    for i in range(2, X+1) if len(set(factor(i))) == 1)
    k0 = math.ceil(4*X/(1+X.bit_length()))
    assert k0 == 33 and Decimal("33.08844") < abs(mixed) < Decimal("33.08845")
    print(f"C7 at N=66: signed F={mixed:.8f}, K0={k0}, certified K=66")


def test_signs_and_traces():
    limit = 10000
    mob = [0] + [mu(n) for n in range(1, limit + 1)]
    b = [0] * (limit + 1)
    for d in range(1, limit + 1):
        for k in range(1, limit//d + 1):
            b[k*d] += mob[k]*mob[d]
    trace = [0] * (limit + 1)
    for d in range(1, limit + 1):
        if d % 3:
            for v in range(d, limit + 1, d):
                trace[v] += b[d]
            for v in range(9*d, limit + 1, 9*d):
                trace[v] -= b[d]
    deriv = [0] * (limit + 1)
    for n in range(1, limit + 1):
        ps = factor(n)
        if ps:
            p = ps[0]
            deriv[n] = n//p + p*deriv[n//p]
        lam = (-1)**len(ps)
        if n % 2:
            assert (-1)**deriv[n] == lam
        assert (math.gcd(deriv[n], n) == 1) == (mob[n] != 0)
        # Sign by inversion count of the actual disjoint permutation.
        perm = []
        for exponent in Counter(ps).values():
            start = len(perm)
            perm.extend([*range(start+1, start+exponent+1), start])
        inv = sum(x > y for x, y in combinations(perm, 2))
        assert (-1)**inv == lam
        assert ((-1)**inv if len(set(ps)) == len(ps) else 0) == mob[n]
        u = n
        while u % 3 == 0:
            u //= 3
        assert trace[n] == (n % 9 != 0)*mob[u] == (1-2*(n % 3 == 0))*mob[n]
    for m in range(1, 22):
        for n in range(1, 70):
            assert sum((i+n) % m == i for i in range(m)) == m*(n % m == 0)

    # Check every prefix, exactly, as coefficients of log(p). The right-hand
    # side builds progressions in n; the left uses the original Mobius sign.
    targets = (20, 50, 64, 98, 200, 512, 770, 1000)
    for n in targets:
        D = next(d for d in range(1, n) if (d+1)**5 > n*n)
        short = [0]*n
        long = [0]*n
        for d in range(1, n):
            if d % 3 == 0:
                continue
            part = short if d <= D else long
            for q, sign in ((d, 1), (9*d, -1)):
                for i in range(n % q or q, n, q):
                    part[i] += sign*b[d]
        for i in range(1, n):
            v = n-i
            assert short[i] + long[i] == (1-2*(v % 3 == 0))*mob[v]
            assert short[i] == sum(b[d]*(1-(v % (9*d) == 0))
                                   for d in divisors(v) if d % 3 and d <= D)
    print("Derivative, cycle sign, trace (2): 1..10000; trace (3), short + long:", targets)

    # Independent exact check of the coefficient of P's main term. Rebuild
    # h_M locally and convolve it with b; the primes dividing M have a
    # different Euler factor. Also compare both progression main terms.
    def phi(d):
        value = d
        for p in set(factor(d)):
            value = (value // p) * (p - 1)
        return value

    for n in targets:
        M = 3*n
        D = next(d for d in range(1, n) if (d+1)**5 > n*n)
        h_M = [Fraction(0)] * (D+1)
        for d in range(1, D+1):
            local = (e+1 if M % p == 0 else Fraction(-(e+1), p-1)
                     for p, e in Counter(factor(d)).items())
            h_M[d] = math.prod(local)
            actual = sum(b[k] * h_M[d//k] for k in divisors(d))
            expected = Fraction(b[d]*d, phi(d)) if math.gcd(d, M) == 1 else 0
            assert actual == expected
            if math.gcd(d, M) == 1:
                assert Fraction(1, phi(d)) - Fraction(1, phi(9*d)) == Fraction(5, 6*phi(d))
    print("P: coprime cutoff coefficients, b*h_M and progression main terms:", targets)


def test_reflections():
    # The translated collisions would give period 2d on one parity tail.
    for d in range(1, 26):
        ps = []
        u = 1
        while len(ps) < 2:
            u += 2*d
            if factor(u) == [u]:
                ps.append(u)
        for c in (1, 2):
            x, y = c*ps[0], c*ps[0]*ps[1]
            assert x % (2*d) == y % (2*d)
            assert mu(x)*mu(y) == -1
    print("Opposite signs in the same class mod 2d: d=1..25, both parities")


def test_hankel():
    for m in (32, 64):
        for a in (1, 5):
            for name in ("mu", "lambda"):
                points = [a + 18*j for j in range(2*m - 1)]
                seq = [mu(x) if name == "mu" else (-1)**len(factor(x)) for x in points]
                H = np.array(seq)[np.add.outer(np.arange(m), np.arange(m))]
                fro2 = int(np.sum(H*H))
                sigma = np.linalg.svd(H, compute_uv=False)
                assert np.isclose(fro2, sigma @ sigma)
                print(f"Hankel {name:6s} a={a} m={m}: F^2={fro2}, stable rank={fro2/sigma[0]**2:.3f}")
    # A moving origin can be chosen to annihilate an entire Mobius window.
    for m in (3, 6, 12):
        primes = [p for p in range(5, 200) if factor(p) == [p]][:2*m-1]
        j0, modulus = 0, 1
        for j, p in enumerate(primes):
            q = p*p
            residue = -j - pow(18, -1, q)
            j0 += modulus*((residue-j0)*pow(modulus, -1, q) % q)
            modulus *= q
        assert all((1+18*(j0+j)) % (p*p) == 0 for j, p in enumerate(primes))
        print(f"CRT zero window: m={m}, J={j0}" if m == 3 else f"CRT zero window: m={m}, {2*m-1} positions")


def test_local_and_rough():
    with (HERE.parent/"T9-atlas"/"rough.csv").open(newline="") as stream:
        archived = [r for r in csv.DictReader(stream) if r["model"] == "prime"]
    limit = max(int(r["N"]) for r in archived)
    spf = np.arange(limit+1, dtype=np.int32)
    for p in range(2, math.isqrt(limit)+1):
        if spf[p] == p:
            view = spf[p*p::p]
            np.minimum(view, p, out=view)
    primes = np.flatnonzero(spf[2:] == np.arange(2, limit+1)) + 2
    L = np.zeros(limit+1)
    for p in map(int, primes):
        power = p
        while power <= limit:
            L[power] = math.log(p)
            power *= p
    for n in (1000000, 1000004):
        v = n - np.arange(1,n)
        local = np.where(v % 9 == 0, 0, np.where(v % 3 == 0, -1, 1))
        weighted = L[1:n] * local
        F, S = weighted.sum(), weighted[v % 3 == 0].sum()
        residues = Counter(0 if (n-i) % 3 else 2 if (n-i) % 9 == 0 else 1
                           for i in (1, 2, 4, 5, 7, 8))
        assert residues == {0:3, 1:2, 2:1}
        print(f"Local model N={n}: F/N={F/n:.7f}, S/N={S/n:.7f}, delta/N={(S-F/2)/n:.7f}")
    ratios = []
    for row in archived:
        n = int(row["N"])
        lo, hi = (n+2)//3, 2*n//3
        ps = primes[(primes >= lo) & (primes <= hi)]
        v = n-ps
        # Independent rough test by trial of the least factor and columnwise
        # division by spf. Compute O_z by sign, B_3 by repetitions, B_1 by primality.
        rough = spf[v] > math.isqrt(math.isqrt(n))
        assert all(int(spf[w])**4 > n for w in v[rough])
        quotient = v.copy()
        omega = np.zeros(len(v), dtype=int)
        while np.any(quotient > 1):
            mask = quotient > 1
            omega[mask] += 1
            quotient[mask] //= spf[quotient[mask]]
        odd = rough & (omega % 2 == 1)
        triple = rough & (omega == 3)
        prime = spf[v] == v
        assert np.all(omega[rough] <= 3) and np.array_equal(odd, triple | prime)
        assert not np.any(triple & prime)
        singular = 2*0.6601618158468696
        for p in set(factor(n)) - {2}:
            singular *= (p-1)/(p-2)
        M = singular*(hi-lo+1)/math.log(n)
        B1, B3, O = [math.fsum(L[ps[mask]]) for mask in (prime, triple, odd)]
        assert math.isclose(B1, O-B3)
        for key, value in (("odd_over_M", O), ("triple_over_M", B3), ("true_complement_over_M", B1)):
            assert math.isclose(value/M, float(row[key]), rel_tol=1e-12)
        ratios.append((O/M,B3/M))
    for label, col in zip(("O_z/M", "B_3/M"), zip(*ratios)):
        print(f"11 rough targets {label}: {min(col):.6f} .. {max(col):.6f}")


def test_atlas():
    mandatory = {*range(119, 140), 148, 149, 150}
    rest = sorted(set(range(1,151)) - mandatory)
    draw = random.Random(SEED).sample(rest, 25-len(mandatory))
    assert draw == [37] and 4694*4693 == 22028942
    for a in range(2, 17):
        c = 8*a*a + 8*a + 1
        B = lambda k: math.comb(2*k, k)
        assert B(a)*B(2*a+2)*B(c) == B(a+1)*B(2*a)*B(c+1)
    def jacobian_example(x,y,z):
        t = 1+x*y
        return (t**3*z+y*y*t*(1+3*t), y+3*x*t*t*z+3*x*y*y*(1+3*t),
                2*x-3*x*x*y-x**3*z)

    def determinant(x, y, z):
        # Forward differentiation of exactly the three coordinates above.
        t = 1+x*y
        dt1 = 3*t*t*z + y*y*(1+6*t)
        dt2 = 2*t*z + 3*y*y
        a, b, c = y*dt1, x*dt1 + 2*y*t*(1+3*t), t**3
        d = 3*(t*t*z + y*y*(1+3*t)) + 3*x*y*dt2
        e, f = 1+3*x*(2*y*(1+3*t)+x*dt2), 3*x*t*t
        g, h, k = 2-6*x*y-3*x*x*z, -3*x*x, -x**3
        return a*(e*k-f*h) - b*(d*k-f*g) + c*(d*h-e*g)

    w, s, t = Fraction(-1,4), Fraction(3,2), Fraction(13,2)
    assert all(jacobian_example(*x) == (w, 0, 0) for x in ((0,0,w),(1,-s,t),(-1,s,t)))
    # Each determinant term differentiates once in x, y and z. From the
    # three coordinate polynomials its separate degrees are at most 8,7,2.
    assert all(determinant(x,y,z) == -2 for x,y,z in product(range(9), range(8), range(3)))
    assert (1+4j)*(5+4j) == -11+24j
    assert 11*13 - 7*9 == 20*(11-7) != 60*(11-7)
    print("Atlas: #149 determinant on a determining grid of 216 integer points; three rational preimages")
    print(f"Atlas seed {SEED}: random #{draw[0]:03d} + {len(mandatory)} mandatory; #121,124,149 checked")


if __name__ == "__main__":
    test_sidon()
    test_atoms()
    test_signs_and_traces()
    test_reflections()
    test_hankel()
    test_local_and_rough()
    test_atlas()
