"""Cross-check large counts and the arithmetic/normalization used in the tables."""
import csv
from math import isqrt, log, prod
import numpy as np
from scipy.integrate import quad
import analyze as exp


def read(name):
    with open(name) as f:
        return list(csv.DictReader(f))


def odd_prime_divisors(n):
    factors = []
    while n % 2 == 0:
        n //= 2
    p = 3
    while p*p <= n:
        if n % p == 0:
            factors.append(p)
            while n % p == 0:
                n //= p
        p += 2
    if n > 1:
        factors.append(n)
    return factors


def check():
    X = exp.X
    flags = np.ones(X//2, dtype=bool)
    flags[0] = False
    for p in range(3, isqrt(X)+1, 2):
        if flags[p//2]:
            flags[p*p//2::p] = False
    # r(2i) is odd exactly when the diagonal pair (i,i) exists.
    for a in range(1, X//2+1, 500000):
        i = np.arange(a, min(a+500000, X//2+1))
        expected = (i == 2) | ((i % 2 == 1) & flags[i//2])
        assert np.array_equal(exp.COUNTS[i] % 2, expected)
    print(f'parity_checked={X//2}')
    primes = 2*np.flatnonzero(flags)+1
    worst = read('worst.csv')
    candidates = {int(row['N']) for row in worst if int(row['k']) >= X.bit_length()-3}
    candidates.update(exp.WINDOWS)
    for n in sorted(candidates):
        p = primes[:np.searchsorted(primes, n-2, side='right')]
        actual = np.count_nonzero(flags[(n-p)//2]) + (n == 4)
        assert exp.COUNTS[n//2] == actual
    print(f'direct_ordered_counts_checked={len(candidates)}')
    discrepancy = 0.
    for row in worst:
        n = int(row['N'])
        fac = prod((p-1)/(p-2) for p in odd_prime_divisors(n))
        I = 2*quad(lambda t: 1/(log(t)*log(n-t)), 2, n/2, epsrel=3e-13)[0]
        discrepancy = max(discrepancy, abs(float(row['HL'])/(2*exp.C2*fac*I)-1))
    print(f'worst_HL_checked={len(worst)} max_rel={discrepancy:.3g}')
    assert discrepancy < 1e-10
    # Rebuild small-window models directly from the two local densities.
    x = exp.WINDOWS[0]
    N = np.arange(2*((x+3)//4), x+1, 2)
    r = exp.COUNTS[N//2].astype(float)
    spline, _ = exp.integral_spline()
    model = N*spline(np.log(N))
    curves = {row['w']: float(row['E']) for row in read('compression.csv') if int(row['X']) == x}
    gap = 0.
    for p in exp.LAYERS:
        denom = (1-1/p)**2
        model *= np.where(N % p == 0, (1-1/p)/denom, (1-2/p)/denom)
        gap = max(gap, abs(np.mean((r-model)**2)/np.mean(r**2) - curves[str(p)]))
    print(f'direct_layer_E_checked={len(exp.LAYERS)} X={x} max_abs={gap:.3g}')
    assert gap < 1e-12


if __name__ == '__main__':
    check()
