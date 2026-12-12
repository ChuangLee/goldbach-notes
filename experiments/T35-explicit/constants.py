"""Conductor by conductor evaluation. Run from the project root via tools/run-limited.sh."""
from functools import lru_cache
import math

import numpy as np

EULER = 0.577215664901532861
STIELTJES1 = -0.072815845483676725
G = -math.log(2 * math.pi) - EULER


def prime_factors(n):
    factors = []
    p = 2
    while p * p <= n:
        if n % p == 0:
            factors.append(p)
            while n % p == 0:
                n //= p
        p = 3 if p == 2 else p + 2
    if n > 1:
        factors.append(n)
    return factors


def mangoldt(n):
    factors = prime_factors(n)
    return math.log(factors[0]) if len(factors) == 1 else 0.


def conductor_factors(limit):
    """None at even or nonsquarefree conductors, and () at 1."""
    fac = [None] * (limit + 1)
    for d in range(1, limit + 1, 2):
        primes = tuple(prime_factors(d))
        if math.prod(primes) == d:
            fac[d] = primes
    return fac


@lru_cache(maxsize=256)
def cyclic_residues(p):
    factors = prime_factors(p - 1)
    g = next(a for a in range(2, p) if all(pow(a, (p-1)//q, p) != 1 for q in factors))
    powers = np.empty(p - 1, dtype=np.int32)
    a = 1
    for j in range(p - 1):
        powers[j] = a
        a = a * g % p
    return powers


def hurwitz_coefficients(x):
    """Constant and linear Laurent coefficients of zeta(s,x) at 1, via Euler–Maclaurin."""
    t = x + 12.
    log_t = np.log(t)
    constant = -log_t + .5 / t
    linear = .5 * log_t**2 - .5 * log_t / t
    for j in range(12):
        u = x + j
        constant += 1. / u
        linear -= np.log(u) / u
    # B_{2r}/(2r); derivative of (s)_{2r-1} contributes H_{2r-1}.
    bernoulli = (1/12, -1/120, 1/252, -1/240, 1/132, -691/32760)
    for r, coefficient in enumerate(bernoulli, 1):
        tail = coefficient * t**(-2*r)
        constant += tail
        linear += tail * (sum(1/j for j in range(1, 2*r)) - log_t)
    return constant, linear


def log_derivative_transform(d, factors):
    """M_d(a) = sum_primitive conj(chi(a)) L'(1,chi)/L(1,chi), indexed by a."""
    residues = np.array(0, dtype=np.int64)
    for p in factors:
        m = d // p
        basis = m * pow(m, -1, p)
        residues = (residues[..., None] + basis * cyclic_residues(p).astype(np.int64)) % d
    c0, c1 = hurwitz_coefficients(residues / d)
    primitive = (slice(1, None),) * len(factors)
    ratios = np.zeros(residues.shape, dtype=np.complex128)
    ratios[primitive] = np.fft.fftn(c1)[primitive] / np.fft.fftn(c0)[primitive] - math.log(d)
    transformed = residues.size * np.fft.ifftn(ratios)
    if np.max(np.abs(transformed.imag)) > 2.e-8:
        raise ArithmeticError(f'unexpected imaginary part at {d}')
    out = np.zeros(d)
    out[residues.ravel()] = transformed.real.ravel()
    return out


def gamma_terms(k):
    even = -math.log(math.pi) - EULER - 2*math.log(2)
    odd = -math.log(math.pi) - EULER
    if k > 1:
        even -= (k-1)*math.atanh(1/k) + math.log((k+1)/2)
        odd -= -(k-1)/2*math.log1p(-1/k**2) + math.log(2*k/(k+1))
    return even, odd


def conductor_sums(ks, fac):
    """Return B_d(k) including the conductor-one pole, and the primitive counts."""
    ks = np.asarray(ks, dtype=np.int64)
    positive = np.array([n for n in range(2, int(ks.max())+1) if mangoldt(n)])
    short_weight = np.array([mangoldt(n) for n in positive])[:, None] * np.maximum(ks/positive[:, None]-1, 0)
    # First two rows handle the conductor and parity terms in the same character table.
    nrows = np.r_[1, -1, positive][:, None]
    even, odd = np.array([gamma_terms(int(k)) for k in ks]).T
    avg, diff = (even+odd)/2, (even-odd)/2
    vals = np.zeros((len(fac), len(ks)))
    counts = np.zeros(len(fac))
    counts[1] = 1
    vals[1] = even + (ks+1)*(1+EULER) + (1.-ks)*np.log(ks) + short_weight.sum(axis=0)
    for d in range(3, len(fac), 2):
        factors = fac[d]
        if factors is None:
            continue
        counts[d] = math.prod(p-2 for p in factors)
        sums = log_derivative_transform(d, factors)
        table = np.ones((len(nrows), len(ks)), dtype=np.int64)
        for p in factors:
            unit = (nrows % p != 0) & (ks % p != 0)
            table *= unit * ((p-1)*((nrows-ks) % p == 0) - 1)
        inverses = [pow(int(k), -1, d) if math.gcd(int(k), d) == 1 else 0 for k in ks]
        vals[d] = (table[0]*(math.log(d) + avg) + table[1]*diff +
                   ks*sums[ks % d] + sums[inverses] + (short_weight*table[2:]).sum(axis=0))
    return vals, counts


def universal_derivatives(limit):
    """Free odd primes; log H derivatives at 0. Keep expressions stable for large p."""
    sieve = np.ones(limit+1, dtype=bool)
    sieve[:2] = False
    for p in range(2, math.isqrt(limit)+1):
        if sieve[p]:
            sieve[p*p::p] = False
    primes = np.flatnonzero(sieve)[1:].astype(float)
    logp = np.log(primes)
    first = (logp / (primes*(primes-1))).sum()
    second = (-(3*primes**2-3*primes+1)*logp**2 / (primes**2*(primes-1)**2)).sum()
    return first, second


class Layer:
    def __init__(self, k, fixed, fac, universal):
        # fixed[p] is 1 for a required divisor and 0 for an excluded divisor.
        # Powers of two do not affect these local weights on the even integers.
        kprimes = set(prime_factors(k)) - {2}
        exceptional = kprimes | (set(fixed) - {2})
        first = math.log(2) + universal[0]
        second = -2 * math.log(2)**2 + universal[1]
        self.h0 = .5
        self.loc = 1.
        weights = {}
        for p in sorted(exceptional):
            prob = fixed.get(p, 1/p)
            t = (p-1)/(p-2)
            if p in kprimes:
                self.loc *= prob + (1-prob)/math.sqrt(t)
                a = 0.
            else:
                a = (1-prob)/(1+prob/(p-2))
            weights[p] = a
            b = a/(p-2)
            self.h0 *= (1-1/p)*(1+b)
            logp = math.log(p)
            first += logp*(1/p-b/(1+b))
            second += logp**2*(b/(1+b)**2 - (p-1)/p**2)
        self.w = self.loc/self.h0
        self.first = first
        self.second = second + first**2  # H''/H
        self.weight = np.zeros(len(fac))
        for d, factors in enumerate(fac):
            if factors is not None:
                self.weight[d] = math.prod(weights.get(p, (p-2)/(p-1))/(p-2)**2 for p in factors)


def moment(k, layer, vals, counts, lo, hi, cutoffs):
    d = np.arange(len(counts))
    logd = np.log(np.maximum(d, 1))
    lam = mangoldt(k)
    mean_log = (hi*math.log(hi) - lo*math.log(lo))/(hi-lo) - 1
    mean_square = (hi*(math.log(hi)**2-2*math.log(hi)+2) -
                   lo*(math.log(lo)**2-2*math.log(lo)+2))/(hi-lo)
    kappa = EULER + layer.first
    if k == 1:
        residual = vals - counts*(logd+G)
        conductor_constant = STIELTJES1-EULER*layer.first-layer.second/2+G*kappa
        leading = .5*mean_square + 2*G*mean_log
    else:
        residual = vals + lam*counts
        conductor_constant = -lam*kappa
        leading = -2*lam*layer.loc/math.sqrt(k)*mean_log
    scale = 4/math.sqrt(k)
    cumulative = np.cumsum(layer.weight*residual)
    constants = scale*(layer.w*cumulative[np.asarray(cutoffs)] + layer.loc*conductor_constant)
    # Exact window integration of the finite diagonal with its CRT mean weights.
    fraction = np.clip((hi - d.astype(float)**2)/(hi-lo), 0, 1)
    if d[-1] < math.isqrt(hi-1):
        raise ValueError('conductor table is shorter than the finite sample cutoff')
    finite = scale*layer.w*np.dot(layer.weight*vals, fraction)
    return constants, leading+constants[-1], finite
