"""Reproduce the three fixed-target tests. Requires Python 3 and NumPy."""
import csv
import math
from pathlib import Path

import numpy as np


OUT = Path(__file__).resolve().parent
TARGETS = (16382, 16384, 30030, 100000, 131070, 131072, 262144,
           510510, 1000000, 1048574, 1048576)
TWIN_PRODUCT = 0.6601618158468696
SEED = 2601208


def integer_power_floor(n, a, b):
    guess = int(n ** (a / b))
    while (guess + 1) ** b <= n ** a:
        guess += 1
    while guess ** b > n ** a:
        guess -= 1
    return guess


def sieve(limit):
    prime = np.ones(limit + 1, dtype=bool)
    prime[:2] = False
    for p in range(2, math.isqrt(limit) + 1):
        if prime[p]:
            prime[p*p::p] = False
    primes = np.flatnonzero(prime)
    omega = np.zeros(limit + 1, dtype=np.int8)
    mu = np.ones(limit + 1, dtype=np.int8)
    lpf = np.zeros(limit + 1, dtype=np.int32)
    mangoldt = np.zeros(limit + 1)
    for value in primes:
        p = int(value)
        lpf[p::p] = p
        mu[p::p] *= -1
        if p*p <= limit:
            mu[p*p::p*p] = 0
        power = p
        while power <= limit:
            omega[power::power] += 1
            mangoldt[power] = math.log(p)
            power *= p
    mu[0] = 0
    return prime, primes, omega, mu, lpf, mangoldt


def totients(limit, primes):
    phi = np.arange(limit + 1)
    for p in primes[primes <= limit]:
        phi[p::p] -= phi[p::p] // p
    return phi


def singular(n, primes):
    result = 2 * TWIN_PRODUCT
    for p in primes[(primes > 2) & (primes <= n)]:
        if n % p == 0:
            result *= (p - 1) / (p - 2)
    return result


def models(n, prime, omega, mangoldt):
    indices = np.arange(1, n)
    prime_log = np.where(prime[:n], mangoldt[:n], 0.)
    # One coin per unordered reflected prime pair. Erase a diagonal pair.
    left = indices[(indices < n - indices) & prime[indices] & prime[n - indices]]
    right = n - left
    rng = np.random.default_rng(SEED + n)
    keep_left = rng.integers(0, 2, size=len(left), dtype=np.int8)
    diluted = prime_log.copy()
    diluted[left] *= 2 * keep_left
    diluted[right] *= 2 * (1 - keep_left)
    diluted[n // 2] = 0.
    assert not np.any(diluted[1:] * diluted[:0:-1])
    fake = np.zeros(n)
    on = (indices > 1) & (np.gcd(indices, 2310) == 1) & (omega[indices] % 2 == 0)
    fake[indices[on]] = prime_log.sum() / np.count_nonzero(on)
    return (("prime", prime_log, mangoldt[:n]),
            ("diluted", diluted, diluted + (mangoldt[:n] - prime_log)),
            ("lambda-wheel", fake, fake))


def reverse_sums(a):
    return np.cumsum(a[::-1])[::-1]


def signed_block(n, name, weight, mu, phi, check=False):
    d = integer_power_floor(n, 12, 25)
    upper = (n - 1) // d
    root = math.isqrt(n)
    # Strictly q*d < v < n. The last nominal column is empty if q*d = n-1.
    v = np.arange(n)
    logs = np.log(np.maximum(1, v))
    b = np.zeros(n)
    b[1:] = weight[n-1:0:-1] * mu[1:n]
    tail_b = np.r_[reverse_sums(b), 0.]
    tail_log = np.r_[reverse_sums(b * logs), 0.]
    output = []
    for label, lo, hi in (("below", root // 2 + 1, root),
                           ("above", root + 1, upper),
                           ("last_dyadic", upper // 2 + 1, upper)):
        signed, absolute = 0., 0.
        positive = negative = zero = 0
        for q in range(lo, hi + 1):
            if not mu[q] or math.gcd(q, n) != 1:
                continue
            start = q*d + 1
            logq = math.log(q)
            multiples = slice(q*(d+1), n, q)
            observed = np.sum(b[multiples] * (logs[multiples] - logq))
            center = (tail_log[start] - logq * tail_b[start]) / phi[q]
            col = mu[q] * (observed - center)
            if check:
                ref = sum(weight[k] * int(mu[n-k]) * math.log((n-k)/q)
                          * (int((n-k) % q == 0) - 1 / phi[q])
                          for k in range(1, n-q*d))
                assert math.isclose(col, mu[q]*ref, abs_tol=1e-8)
            signed += col
            absolute += abs(col)
            positive += int(col > 0)
            negative += int(col < 0)
            zero += int(col == 0)
        output.append(dict(N=n, model=name, band=label, D=d, q_min=lo, q_max=hi,
                           columns=positive+negative+zero, positive=positive, negative=negative,
                           zero=zero, signed_per_N=signed/n, abs_per_N=absolute/n,
                           signed_to_abs=abs(signed)/absolute if absolute else 0.,
                           L_abs_signed_per_N=math.log(n)*abs(signed)/n))
    return output


def rough_mass(n, name, weight, prime, primes, omega, singular_n):
    interval = np.arange((n + 2) // 3, 2*n // 3 + 1)
    v = n - interval
    z = math.isqrt(math.isqrt(n))
    rough = np.ones(n, dtype=bool)
    for p in primes[primes <= z]:
        rough[p::p] = False
    odd = rough[v] & (omega[v] % 2 == 1)
    triple = rough[v] & (omega[v] == 3)
    assert np.array_equal(odd, prime[v] | triple)
    h = len(interval)
    reference = singular_n * h / math.log(n)
    weights = weight[interval]
    odd_mass, triple_mass, prime_mass = (weights[sel].sum() for sel in
                                         (odd, triple, prime[v]))
    assert math.isclose(odd_mass - triple_mass, prime_mass, abs_tol=1e-7)
    return dict(N=n, model=name, z=z, interval_size=h, M=reference,
                odd_over_M=odd_mass/reference, triple_over_M=triple_mass/reference,
                true_complement_over_M=prime_mass/reference,
                self_over_S_times_length=np.dot(weights, weight[v])/(singular_n*h))


def witnesses(n, prime, lpf, diluted):
    interval = np.arange((n + 2) // 3, 2*n // 3 + 1)
    primes_in = interval[prime[interval]]
    large = gcd_ok = fermat_ok = cert = cross = self_count = 0
    fermat_composites = fermat_primes_without_gcd = 0
    for first in primes_in:
        p = int(first)
        m = n - p
        r = int(lpf[m-1])
        if r*r <= m:
            continue
        large += 1
        k = (m-1) // r
        good_gcd = math.gcd(pow(2, k, m)-1, m) == 1
        fermat = pow(2, m-1, m) == 1
        gcd_ok += good_gcd
        fermat_ok += fermat
        if fermat and not good_gcd:
            fermat_composites += int(not prime[m])
            fermat_primes_without_gcd += int(prime[m])
        if good_gcd and fermat:
            assert prime[m]
            cert += 1
            cross += int(diluted[p] > 0)
            self_count += int(diluted[p] > 0 and diluted[m] > 0)
    true_pairs = int(np.count_nonzero(prime[n - primes_in]))
    assert cert <= true_pairs and self_count == 0
    return dict(N=n, prime_inputs=len(primes_in), large_factor=large, gcd_pass=gcd_ok,
                fermat_pass=fermat_ok, fermat_composites=fermat_composites,
                fermat_primes_without_gcd=fermat_primes_without_gcd,
                certified=cert, prime_pairs=true_pairs,
                pool_fraction=gcd_ok/len(primes_in), certified_fraction=cert/true_pairs,
                diluted_input_certified=cross, diluted_both=self_count)


def write(name, rows):
    with (OUT/name).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    prime, primes, omega, mu, largest, mangoldt = sieve(max(TARGETS))
    phi = totients(2*math.isqrt(max(TARGETS)), primes)
    signed_rows, rough_rows, witness_rows = [], [], []
    # Trial division checks the arithmetic tables independently of the sieve.
    for m in range(2, 513):
        x, factors, d = m, [], 2
        while d*d <= x:
            while x % d == 0:
                factors.append(d)
                x //= d
            d += 1
        if x > 1:
            factors.append(x)
        distinct = set(factors)
        assert prime[m] == (len(factors) == 1) and largest[m] == max(factors)
        assert omega[m] == len(factors)
        assert mu[m] == ((-1)**len(factors) if len(distinct) == len(factors) else 0)
        assert math.isclose(mangoldt[m], math.log(factors[0]) if len(distinct) == 1 else 0.)
        assert phi[m] == sum(math.gcd(a, m) == 1 for a in range(1, m + 1))
    # Direct n-summation independently checks the column signs and endpoints.
    signed_block(1430, "test", mangoldt[:1430], mu, phi, check=True)
    for n in TARGETS:
        weights = models(n, prime, omega, mangoldt)
        singular_n = singular(n, primes)
        for label, prime_weight, mixed_weight in weights:
            signed_rows.extend(signed_block(n, label, mixed_weight, mu, phi))
            rough_rows.append(rough_mass(n, label, prime_weight, prime, primes,
                                         omega, singular_n))
        witness_rows.append(witnesses(n, prime, largest, weights[1][1]))
    write("signed-blocks.csv", signed_rows)
    write("rough.csv", rough_rows)
    write("witnesses.csv", witness_rows)


if __name__ == "__main__":
    main()
