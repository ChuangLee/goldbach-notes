"""Recompute finite-conductor constants using Fourier transforms on the unit groups.

Run from the project root with the memory-limited command in codex-tasks/R16-report.md.
"""

import math
import resource
import sys
from functools import lru_cache

import numpy as np
from scipy.fft import fftn, ifftn
from scipy.interpolate import CubicSpline


KS = (1, 2, 4, 6, 53)
EULER = 0.57721566490153286
STIELTJES1 = -0.07281584548367672
G = -EULER - math.log(2 * math.pi)
LOG2 = math.log(2)


def factors(n):
    """Prime factors with multiplicity, for the small integers in this check."""
    out = []
    p = 2
    while p * p <= n:
        while n % p == 0:
            out.append(p)
            n //= p
        p = 3 if p == 2 else p + 2
    if n > 1:
        out.append(n)
    return out


def mangoldt(n):
    primes = set(factors(n))
    return math.log(primes.pop()) if len(primes) == 1 else 0.0


def finite_prime_derivatives(limit):
    sieve = np.ones(limit + 1, dtype=bool)
    sieve[:2] = False
    for p in range(2, math.isqrt(limit) + 1):
        if sieve[p]:
            sieve[p * p :: p] = False
    p = np.flatnonzero(sieve)[1:].astype(float)
    logp = np.log(p)
    first = logp / (p * (p - 1))
    second = -logp**2 * (3 * p * (p - 1) + 1) / (p * (p - 1))**2
    return float(np.sum(first)), float(np.sum(second))


def infinite_prime_derivatives():
    """Odd prime zeta from Möbius inversion of log(zeta(s)*(1-2**-s)).

    Compute the latter's derivatives via the Euler transform of Dirichlet eta.
    The binomial tail weights collect the first 128 transformed terms.
    """
    count = 128
    binom = [math.comb(count, j) for j in range(count + 1)]
    weights = [(-1)**(n-1) * (sum(binom[n:]) / 2**count)
               for n in range(1, count + 1)]
    cutoff = 64
    first, second = {}, {}
    for s in range(2, cutoff + 1):
        terms = [w * n**(-s) for n, w in enumerate(weights, 1)]
        eta = math.fsum(terms)
        eta1 = math.fsum(-x * math.log(n) for n, x in enumerate(terms, 1))
        eta2 = math.fsum(x * math.log(n)**2 for n, x in enumerate(terms, 1))
        t = 2**s
        first[s] = eta1 / eta + LOG2 / (t-1) - LOG2 / (t/2-1)
        second[s] = (eta2 / eta - (eta1 / eta)**2
                     - LOG2**2 * t / (t-1)**2 + LOG2**2 * (t/2) / (t/2-1)**2)
    first_terms, second_terms = [], []
    for r in range(2, cutoff + 1):
        for m in range(1, cutoff // r + 1):
            fac = factors(m)
            if len(fac) != len(set(fac)):
                continue
            mu = (-1)**len(fac)
            first_terms.append(-mu * first[r*m])
            second_terms.append(-max(r, 3) * m * mu * second[r*m])
    return math.fsum(first_terms), math.fsum(second_terms)


def hurwitz_regular(x):
    """Constant and linear regular coefficients of zeta(1+s,1+x) at s=0."""
    # Euler–Maclaurin from y=24+x; B_(2j)/(2j) multiplies y**(-2j).
    y = 24 + x
    logy = np.log(y)
    a = -logy + 0.5 / y
    b = 0.5 * logy**2 - 0.5 * logy / y
    for j in range(1, 24):
        t = j + x
        a += 1 / t
        b -= np.log(t) / t
    bernoulli = (1/6, -1/30, 1/42, -1/30, 5/66, -691/2730)
    for j, bern in enumerate(bernoulli, 1):
        term = (bern / (2*j)) * y**(-2*j)
        a += term
        harmonic = sum(1/i for i in range(1, 2*j))
        b += term * (harmonic - logy)
    return np.stack((a, b), axis=-1)


def make_regular_spline():
    x = np.linspace(0, 1, 4097)
    spline = CubicSpline(x, hurwitz_regular(x))
    midpoints = (x[:-1] + x[1:]) / 2
    discrepancy = np.max(np.abs(spline(midpoints) - hurwitz_regular(midpoints)))
    assert discrepancy < 3e-14, discrepancy
    return spline


def cyclic_units(p):
    divisors = set(factors(p - 1))
    generator = next(g for g in range(2, p)
                     if all(pow(g, (p-1)//q, p) != 1 for q in divisors))
    powers = np.empty(p - 1, dtype=np.int32)
    r = 1
    for j in range(p - 1):
        powers[j] = r
        r = (r * generator) % p
    return powers


# A large prime's table is needed only a few times. Cache the small ones.
small_units = lru_cache(maxsize=64)(cyclic_units)


def derivative_sums(d, primes, spline):
    """Return sum_chi* conjugate(chi(k)) D_chi and its value at k^{-1}."""
    tables = [small_units(p) if p <= 257 else cyclic_units(p) for p in primes]
    residues = np.array(0, dtype=np.int64)
    for p, powers in zip(primes, tables):
        cofactor = d // p
        crt = cofactor * pow(cofactor, -1, p)
        residues = residues[..., None] + crt * powers.astype(np.int64)
    residues %= d

    # Remove the Hurwitz pole before the transform. Its character sum is zero.
    x = np.arange(1, d+1, dtype=float) / d
    regular = spline(x)
    val = fftn((1/x + regular[:, 0])[residues-1])
    deriv = fftn((-np.log(x)/x + regular[:, 1])[residues-1])
    primitive = (slice(1, None),) * len(primes)
    ratios = np.zeros_like(deriv)
    ratios[primitive] = deriv[primitive] / val[primitive] - math.log(d)
    sums = ifftn(ratios) * ratios.size
    assert np.max(np.abs(sums.imag)) < 2e-8
    out = {}
    for k in KS:
        if math.gcd(k, d) == 1:
            idx = tuple(int(np.flatnonzero(t == k % p)[0])
                        for p, t in zip(primes, tables))
            out[k] = (sums[idx].real, sums[tuple(-j for j in idx)].real)
    return out


def archimedean(k):
    even = -math.log(math.pi) - EULER - 2*LOG2
    odd = -math.log(math.pi) - EULER
    if k > 1:
        even -= (k-1)*math.atanh(1/k) + math.log((k+1)/2)
        odd -= -(k-1)/2*math.log1p(-1/k**2) + math.log(2*k/(k+1))
    return even, odd


ARCH = {k: archimedean(k) for k in KS}
SHORT = {k: [(n, mangoldt(n) * (k/n-1)) for n in range(2, k)
             if mangoldt(n) != 0] for k in KS}


def character_sum(n, k, primes):
    total = 1
    for p in primes:
        if (n*k) % p == 0:
            return 0
        total *= p-2 if (n-k) % p == 0 else -1
    return total


def conductor_one(k):
    even, _ = ARCH[k]
    b = even + (k+1)*(1+EULER) + (1-k)*math.log(k)
    b += sum(t for _, t in SHORT[k])
    return b - G if k == 1 else b + mangoldt(k)


def conductor_term(d, primes, k, forward, backward):
    h = math.prod(p-2 for p in primes)
    phi = math.prod(p-1 for p in primes)
    even, odd = ARCH[k]
    j1 = character_sum(1, k, primes)
    parity = character_sum(-1, k, primes)
    b = j1 * (math.log(d) + (even+odd)/2) + parity * (even-odd)/2
    b += k * forward + backward
    b += sum(t * character_sum(n, k, primes) for n, t in SHORT[k])
    r = b - h*(math.log(d)+G) if k == 1 else b + h*mangoldt(k)
    return r / (h*phi)


def constant(k, layer, conductor_sum, prime_derivatives):
    u = LOG2 + prime_derivatives[0]
    if k == 1:
        v = u*u - 2*LOG2**2 + prime_derivatives[1]
        return 4*(2*conductor_sum + STIELTJES1 - EULER*u - v/2 + G*(EULER+u))
    w, ratio = 2.0, 1.0
    for p in set(factors(k)) - {2}:
        t = (p-1)/(p-2)
        theta = {"all": 1/p, "p|N": 1, "p!|N": 0}[layer]
        w *= (theta*t + (1-theta)*math.sqrt(t)) / (1 + 1/(p*(p-2)))
        ratio *= theta + (1-theta)/math.sqrt(t)
        u += math.log(p)/p
    return 4/math.sqrt(k) * (w*conductor_sum - ratio*mangoldt(k)*(EULER+u))


def main(cutoffs):
    if not cutoffs or min(cutoffs) < 1:
        raise ValueError("supply one or more positive conductor cutoffs")
    finite = finite_prime_derivatives(4_000_000)
    infinite = infinite_prime_derivatives()
    print("# odd log H derivatives without the factor at 2", flush=True)
    print("# P=4000000", *finite, "\n# infinite", *infinite, flush=True)
    spline = make_regular_spline()
    print("D\tk\tlayer\tP4000000\tPinf\tconductors\tprimitive_characters", flush=True)
    sums = {k: conductor_one(k) for k in KS}
    count = nchar = 1
    for d in range(1, max(cutoffs) + 1):
        if d > 1 and d % 2:
            primes = factors(d)
            if len(primes) == len(set(primes)):
                count += 1
                nchar += math.prod(p-2 for p in primes)
                for k, (fwd, back) in derivative_sums(d, primes, spline).items():
                    sums[k] += conductor_term(d, primes, k, fwd, back)
        if d in cutoffs:
            for k in KS:
                for layer in (("p|N", "p!|N") if k == 53 else ("all",)):
                    val = constant(k, layer, sums[k], finite)
                    full = constant(k, layer, sums[k], infinite)
                    print(f"{d}\t{k}\t{layer}\t{val:.10f}\t{full:.10f}\t{count}\t{nchar}",
                          flush=True)
    print("# peak RSS KiB", resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


if __name__ == "__main__":
    main(set(map(int, sys.argv[1:])))
