"""Independent finite checks for the R2 report. Run with Python 3, NumPy and SciPy."""

import csv
import gzip
import itertools
import math
from pathlib import Path

import numpy as np
from scipy.special import digamma, roots_legendre


ROOT = Path(__file__).resolve().parents[2]


def prime_flags(limit):
    flags = np.ones(limit + 1, dtype=bool)
    flags[:2] = False
    for p in range(2, math.isqrt(limit) + 1):
        if flags[p]:
            flags[p * p :: p] = False
    return flags


def arithmetic(limit):
    prime = prime_flags(limit)
    mu = np.ones(limit + 1, dtype=int)
    liouville = np.ones(limit + 1, dtype=int)
    mangoldt = np.zeros(limit + 1)
    phi = np.arange(limit + 1)
    for p in map(int, np.flatnonzero(prime)):
        phi[p::p] -= phi[p::p] // p
        mu[p::p] *= -1
        mu[p * p :: p * p] = 0
        power = p
        while power <= limit:
            liouville[power::power] *= -1
            mangoldt[power] = math.log(p)
            power *= p
    mu[0] = liouville[0] = 0
    return prime, mu, liouville, mangoldt, phi


def factors(n):
    result = []
    d = 2
    while d * d <= n:
        power = 1
        while n % d == 0:
            power *= d
            n //= d
        if power > 1:
            result.append((d, power))
        d += 1
    if n > 1:
        result.append((n, n))
    return result


def character_coordinates(n):
    """Local cyclic coordinates for every unit, including the two factors at 2."""
    units = [u for u in range(1, n) if math.gcd(n, u) == 1]
    orders, rows = [], [[] for _ in units]
    for p, power in factors(n):
        if power == 2:
            continue
        if p == 2:
            order = power // 4
            local = {(pow(5, j, power) * (-1) ** s) % power: (s, j)
                     for s in range(2) for j in range(order)}
            orders.extend([2, order])
        else:
            order = power - power // p
            g = next(a for a in range(2, power) if math.gcd(a, p) == 1
                     and all(pow(a, order // l, power) != 1 for l, _ in factors(order)))
            local = {pow(g, j, power): (j,) for j in range(order)}
            orders.append(order)
        for u, row in zip(units, rows):
            row.extend(local[u % power])
    return units, orders, np.array(rows, dtype=int)


def check_conductors(mangoldt, c_w, psi):
    checked, max_s, max_diag = 0, 0.0, 0.0
    for n in range(4, 161, 2):
        units, orders, coordinates = character_coordinates(n)
        period = math.lcm(*orders)
        divisors = [d for d in range(1, n + 1) if n % d == 0]
        kernels = [np.array(units) % d == 1 % d for d in divisors]
        signed_logs, diagonals = [], []
        for index in itertools.product(*(range(o) for o in orders)):
            freq = [j * (period // o) for j, o in zip(index, orders)]
            phases = coordinates @ freq % period
            d = next(d for d, kernel in zip(divisors, kernels) if not phases[kernel].any())
            parity = int(phases[-1] != 0)
            sign = (-1) ** parity
            signed_logs.append(sign * math.log(d))
            if d > 1:
                diagonals.append(sign * (c_w * math.log(d / math.pi) + psi[parity]))
        assert len(signed_logs) == len(units)
        checked += len(units)
        max_s = max(max_s, abs(math.fsum(signed_logs) + mangoldt[n] + mangoldt[n // 2]))
        expected = (-len(units) * (psi[1] - psi[0]) / 2 +
                    c_w * (math.log(math.pi) - mangoldt[n] - mangoldt[n // 2]) - psi[0]) / n
        max_diag = max(max_diag, abs(math.fsum(diagonals) / n - expected))
    assert max_s < 1e-12 and max_diag < 1e-13
    print(f"T1   even N=4..160, characters={checked}, max conductor residual={max_s:.2e}, "
          f"max diagonal residual={max_diag:.2e}")


def bump(u):
    a = 1 - (6 * u - 3) ** 2
    out = np.zeros_like(u)
    mask = a > 0
    out[mask] = np.exp(-1 / a[mask])
    return out


def check_spectrum(mangoldt):
    x, weights = roots_legendre(384)
    u, du = 0.5 + x / 6, weights / 6
    w = bump(u)
    c_w, iw = np.dot(du, w * w), np.dot(du, w)
    kw = np.sum(np.outer(du * w, du * w) / (u[:, None] + u))

    def h(t):
        amp = np.exp(1j * np.outer(t, np.log(u))) @ (w * du / np.sqrt(u))
        return abs(amp) ** 2

    # Independent archimedean integral on [0,960], with the even integrand doubled.
    nodes, coeff = roots_legendre(48)
    t = (np.arange(0, 960, 6)[:, None] + 3 * (1 + nodes)).ravel()
    dt = np.tile(3 * coeff, 160)
    hv = h(t)
    psi = [np.dot(dt * hv, digamma(0.25 + a / 2 + 0.5j * t).real) / math.pi
           for a in (0, 1)]
    assert abs(psi[1] - psi[0] - kw) < 2e-13
    print(f"T1   kappa={kw:.14f}, Psi1-Psi0={psi[1] - psi[0]:.14f}")
    zeros = {}
    with (ROOT / "experiments/E3-character-energy/zeros.csv").open() as stream:
        for row in csv.DictReader(stream):
            zeros.setdefault(int(row["k"]), []).append(float(row["gamma"]))
    for k in (1, 2, 17):
        ordinates = np.array(zeros[k])
        assert ordinates.min() < 0 < ordinates.max() and np.max(abs(ordinates)) <= 360
        tail = c_w * math.log(10009 / math.pi) + psi[k % 2] - h(ordinates).sum()
        assert 0 < tail < 1e-9
        print(f"T1   k={k:2}, signed zeros={len(ordinates)}, formula minus cut={tail:.4e}")
    check_conductors(mangoldt, c_w, psi)

    n = 2 * 10009
    m = math.log(n) + np.dot(du, w * w * np.log(u)) / c_w
    low = np.arange(1, n // 2, 2)
    rng = np.random.default_rng(20261208)
    low = low[rng.random(len(low)) < 4 / m]
    selected = np.where(rng.random(len(low)) < 0.5, low, n - low)
    a = np.zeros(n + 1)
    a[selected] = m * bump(selected / n) / math.sqrt(n)
    a *= math.sqrt(n) * iw / a.sum()
    assert np.dot(a, a[::-1]) == 0 and a[n // 2] == 0
    units, _, coords = character_coordinates(n)
    ordered = np.asarray(units)[np.argsort(coords[:, 0])]
    transform = np.fft.fft(a[ordered])
    odd_twists = np.fft.fft(a[ordered]**2)[1::2]
    composite_sites = np.count_nonzero((a > 0) & ~prime_flags(n))
    print(f"T1   N={n}, positive sites={np.count_nonzero(a)} ({composite_sites} composite), "
          f"G=0, real midpoint={n//2}, max nonprincipal/L={max(abs(transform[1:]))/math.log(n):.4f}, "
          f"max odd twist*sqrt(N)/L^2={max(abs(odd_twists))*math.sqrt(n)/math.log(n)**2:.4f}")


def check_upper_and_ck(prime, mu, liouville):
    xmax = 8192
    kept = prime[:xmax + 1].copy()
    for exponent in range(3, (2 * xmax).bit_length()):
        target = 2 ** exponent
        for p in range(target // 2 + 1, min(xmax + 1, target)):
            if prime[p] and prime[target - p]:
                kept[p] = False
    missing_at = list(range(3, xmax.bit_length()))
    for j in missing_at:
        n = 2 ** j
        assert not np.any(kept[1:n] & kept[n - 1:0:-1])
    print(f"T2   removed {np.count_nonzero(prime[:xmax+1] & ~kept)} primes up to {xmax}, "
          f"no pairs at 2^j for j={missing_at[0]}..{missing_at[-1]}")
    tested = 0
    for n in range(8, 201):
        sites = np.arange(1, n)
        pairs = prime[sites] & prime[n - sites]
        row = liouville[sites] * liouville[n - sites]
        for d in range(1, n):
            mask = sites % d == 0
            loss = abs(row[mask & pairs].sum())
            assert loss <= (np.count_nonzero(prime[:n]) if d == 1 else 1)
            g = math.gcd(n, d)
            reduced = np.arange(d // g, n // g, d // g)
            assert row[mask].sum() == np.sum(liouville[reduced] * liouville[n // g - reduced])
            tested += 1
        large_prime_pairs = np.count_nonzero(pairs & (n - sites > math.isqrt(n)))
        rough = [v for v in range(1, n) if all(p > math.isqrt(n) for p, _ in factors(v))]
        assert sum(liouville[v] for v in rough if prime[n-v]) == int(prime[n-1]) - large_prime_pairs
        if n % 2:
            assert 2 * row[sites % 2 == 0].sum() == row.sum()
        for p in [2, 3, 5, 7]:
            assert not mu[(n - sites)[(n - sites) % (p*p) == 0]].any()
    print(f"T3   {tested} (H,d) divisor-slice and erasure checks; rough endpoint H=8..200")
    # A divisor can hit two distinct first summands when squarefree semiprimes replace primes.
    fake_first = (21, 51)
    for a in fake_first:
        assert a % 3 == 0
        for b in (a, 86 - a):
            assert mu[b] == liouville[b] == 1 and len(factors(b)) == 2
    print("T3   H=86, d=3 hits both 21+65 and 51+35 among squarefree semiprime pairs")


def check_abc(prime, mu):
    p_list = [2, 3, 5, 11]
    n = np.arange(2 * max(p_list) + 2, len(mu), 2)
    ok = np.ones(len(n), dtype=bool)
    for p in p_list:
        ok &= (mu[n - p] != 0) & ~prime[n - p]
    density = (2 - int(2 in p_list)) / 4
    for ell in map(int, np.flatnonzero(prime[:1000])):
        if ell > 2:
            density *= 1 - len({p % (ell * ell) for p in p_list}) / (ell * ell)
    print(f"T4   P={p_list}, first even squarefree-composite witness={n[ok][0]}, "
          f"finite count={ok.sum()} through {n[-1]}, local product for primes <1000={density:.6f}")


def check_huang_li(mu, mangoldt, phi):
    worst_budget, cases, first_witness = 0.0, 0, None
    for n in range(10, 161, 2):
        ns = np.arange(1, n)
        v = n - ns
        b = mangoldt[ns] * mu[v]
        for cut in (3, 4, 7):
            direct = sum(mu[d] * math.log(1 / d) *
                         np.dot(mangoldt[ns], (mu[v] != 0) & (v % d == 0))
                         for d in range(cut + 1, n))
            rectangle, triangle, error, budget = 0., 0., 0., 0.
            for k in range(1, (n + cut - 2) // cut):
                if mu[k] == 0:
                    continue
                hit = (v % k == 0)
                log_weight = np.log(k / v)
                rectangle += mu[k] * np.dot(b[hit], log_weight[hit])
                keep = v > cut * k
                triangle += mu[k] * np.dot(b[hit & keep], log_weight[hit & keep])
                if math.gcd(k, n) == 1:
                    diff = b * (hit - 1 / phi[k])
                    error += mu[k] * np.dot(diff[keep], log_weight[keep])
                    budget += 2 * math.log(n) * np.max(abs(np.cumsum(diff)))
            assert abs(direct - triangle) < 1e-10
            assert abs(error) <= budget + 1e-10
            if budget:
                worst_budget = max(worst_budget, abs(error) / budget)
            if first_witness is None and abs(rectangle - triangle) > 1e-6:
                first_witness = (n, cut, direct, triangle, rectangle)
            cases += 1
    n, cut, direct, tri, rect = first_witness
    print(f"T5a  N={n}, D0={cut}, divisor={direct:.9f}, triangle={tri:.9f}, "
          f"printed rectangle={rect:.9f}; {cases} cases, max |error|/(7)={worst_budget:.4f}")


def convolution(a, b):
    result = np.zeros_like(a, dtype=float)
    for d in np.flatnonzero(a):
        result[d::d] += a[d] * b[1:(len(a)-1)//d+1]
    return result


def check_decomposition(mu, mangoldt):
    limit, cut, z = 1500, 16, 5
    ns = np.arange(limit + 1)
    rough = (ns > 0) & (ns % 2 != 0) & (ns % 3 != 0) & (ns % 5 != 0)
    nu, lam = mu[:limit+1] * rough, mangoldt[:limit+1] * rough
    small = ns <= cut
    reconstructed = (lam * small + convolution(nu * small, rough * np.log(np.maximum(1, ns)))
                     - convolution(convolution(nu * small, lam * small), rough)
                     + convolution(nu * ~small, convolution(lam * ~small, rough)))
    assert np.allclose(lam, reconstructed, rtol=0, atol=1e-12)
    # Two active bands, a passive hit at 2 and a forbidden hit at 13.
    active = [(3, 5), (7, 11)]
    labels = [p*r for p, r in itertools.product(*active)]
    def count_band(x, band):
        return sum(x % p == 0 for p in band)
    def residual_weight(x):
        return (int(x % 2 == 0 and x % 13 != 0) /
                math.prod(1 + count_band(x, band) for band in active))
    square_free_cases, square_failures = 0, 0
    for v in range(1, 5001):
        divisors = [q for q in range(1, 44) if v % q == 0]
        # A nonconstant sign vector avoids a positivity-based test.
        def sign(q):
            return -1 if q % 4 == 1 else 1
        direct = sum(sign(q) * mu[v] for q in divisors
                     if (v//q) % 2 == 0 and (v//q) % 13 != 0
                     and all(count_band(v//q, band) for band in active))
        expanded = 0.
        for a in labels:
            if v % a == 0:
                u = v // a
                expanded += mu[u] * sum(sign(q) * residual_weight(u//q)
                                        for q in divisors if u % q == 0)
        if all(v % (p*p) != 0 for band in active for p in band):
            assert abs(direct - expanded) < 1e-12
            square_free_cases += 1
        elif abs(direct - expanded) > 1e-12:
            square_failures += 1
    assert square_failures > 0
    print(f"T5b  (2) holds through {limit} at U={cut}, z={z}; (4) checked on "
          f"{square_free_cases} eligible v; ignoring marked squares fails on {square_failures}")


def check_coefficients(mu):
    d0, h1 = 140, 4
    coeff = {}
    for h in range(1, h1 + 1):
        for d in range(1, d0 + 1):
            z = math.lcm(h*h, d)
            coeff[z] = coeff.get(z, 0.) - mu[h] * mu[d] * math.log(d)
    primes = np.flatnonzero(prime_flags(d0))
    high = [int(p) for p in primes if p > math.sqrt(d0 * h1*h1)]
    assert all(abs(coeff[p] - math.log(p)) < 1e-12 for p in high)
    print(f"T5c  D0={d0}, H1={h1}, {len(high)} primes above sqrt(Z) have c_p=log p")
    primes = np.flatnonzero(prime_flags(2**18))
    for m in (12, 16, 20, 24):
        n = 2**m
        band = primes[(primes > 2**(m//2)) & (primes <= 2**(3*m//4))]
        ratio = np.sum(np.log(band) / (band - 1)) / (math.log(n) / 4)
        print(f"T5d  N=2^{m}, theta=3/4, coherent sum / (N sqrt(L)/4)={ratio:.5f}")


def check_actual_columns():
    n = 10**6
    _, mu, _, mangoldt, phi = arithmetic(n)
    sites = np.arange(1, n)
    b = mangoldt[sites] * mu[n-sites]
    prefix = np.cumsum(b)
    # Check every prefix, including those between consecutive hits of the column.
    sample = {1, 3, 9, 37, 101, 1009, 2317, 3973}
    widest = 0.
    path = ROOT / "experiments/T5-mixed/columns-1000000.csv.gz"
    with gzip.open(path, 'rt') as stream:
        for row in csv.DictReader(stream):
            q = int(row['q'])
            if q not in sample:
                continue
            column = np.cumsum(b * ((n-sites) % q == 0))
            eq = max(abs(column - prefix/phi[q]))
            widest = max(widest, abs(eq - float(row['max_lambda_centered'])))
            if mu[q] == 0:
                assert not np.any(column)
            sample.remove(q)
    assert not sample and widest < 1e-7
    print(f"T5b  eight stored columns at N=1000000, all prefixes, max discrepancy={widest:.2e}")


def check_dilution(prime, mu, mangoldt, phi):
    for n in (74, 210, 510, 1000):
        ns = np.arange(1, n)
        ordinary = np.where(prime[:n], np.log(np.maximum(np.arange(n), 1)), 0.)
        w = ordinary.copy()
        lower = [p for p in range(2, (n+1)//2) if prime[p] and prime[n-p]]
        unmatched = lower[:3]
        eligible = lower[3:]
        for i in range(0, len(eligible) - 1, 2):
            a, b = eligible[i:i+2]
            for left, right in ((a, b), (n-b, n-a)):
                w[left], w[right] = (2*ordinary[left], 0.) if i % 4 == 0 else (0., 2*ordinary[left])
        if len(eligible) % 2:
            unmatched.append(eligible[-1])
        for p in unmatched:
            w[n-p] = 0.
        w[n//2] = 0.
        g = w[ns] - ordinary[ns]
        v = n - ns
        tol = 1e-10
        assert np.allclose(g * mu[v], -g)
        assert max(abs(np.cumsum(g))) <= 7 * math.log(n)
        assert np.dot(w[ns], w[v]) == 0
        assert abs(np.dot(g, ordinary[v])) <= 7*math.log(n)**2 + tol
        # For (9), compute the entire prefix and modulus maxima and an explicit triangle bound.
        Q = math.isqrt(n)
        diff = (w[ns] - mangoldt[ns]) * mu[v]
        total, upper = 0., 0.
        for q in range(1, Q+1):
            if math.gcd(q, n) != 1:
                continue
            hit = v % q == 0
            if q > 1:
                assert np.count_nonzero(g[hit]) <= 1
                powers = mangoldt[ns] - ordinary[ns]
                upper += (math.log(n) + 7*math.log(n)/phi[q] +
                          powers[hit].sum() + powers.sum()/phi[q])
            total += max(abs(np.cumsum(diff * (hit - 1/phi[q]))))
        assert total <= upper + tol
        print(f"T5e  N={n}, Q={Q}, (9) lhs={total:.6f}, triangle bound={upper:.6f}, "
              f"w*w=0, w*Lambda={np.dot(w[ns], mangoldt[v]):.6f}")


if __name__ == "__main__":
    prime, mu, liouville, mangoldt, phi = arithmetic(100000)
    check_spectrum(mangoldt)
    check_upper_and_ck(prime, mu, liouville)
    check_abc(prime, mu)
    check_huang_li(mu, mangoldt, phi)
    check_decomposition(mu, mangoldt)
    check_actual_columns()
    check_coefficients(mu)
    check_dilution(prime, mu, mangoldt, phi)
