"""Independent finite CRT, Fourier integration, conditioning and one-end fits."""
from fractions import Fraction
import json
from math import ceil, factorial, gcd, isqrt, log, pi, prod
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.linalg import lstsq
from scipy.special import sici

from identities import eliminate


HERE = Path(__file__).resolve().parent


def divisors(n):
    small = [d for d in range(1, isqrt(n) + 1) if n % d == 0]
    return small + [n // d for d in reversed(small) if d * d != n]


def arithmetic(m):
    div = [[]] + [divisors(n) for n in range(1, m + 1)]
    mu = [0, 1]
    for n in range(2, m + 1):
        mu.append(-sum(mu[d] for d in div[n][:-1]))
    mangoldt = np.zeros(m + 1)
    for n in range(2, m + 1):
        p = div[n][1]
        power = n
        while power % p == 0:
            power //= p
        if power == 1:
            mangoldt[n] = log(p)
    return div, mu, mangoldt


def crt_count(n, d, e):
    g = gcd(d, e)
    if n % g:
        return 0
    reduced = e // g
    first = d * ((n // g * pow(d // g, -1, reduced)) % reduced)
    period = d * reduced
    return (n - 1 - first) // period + int(first != 0)


def sharp_response(frequencies, delta, height):
    def primitive(v):
        return v * sici(v * height)[0] - 2 * np.sin(v * height / 2)**2 / height
    return (primitive(frequencies + delta) + primitive(frequencies - delta)
            - 2 * primitive(frequencies)) / (pi * delta)


def readout(n):
    m = n - 1
    div, mu, mangoldt = arithmetic(m)
    ds = np.arange(1, n)
    log_d = np.log(ds)
    b = -np.array(mu[1:]) * log_d
    c = np.array([[crt_count(n, int(d), int(e)) for e in ds] for d in ds])
    u = np.array([[int(d in div[a]) for a in ds] for d in ds])
    assert np.array_equal(c, u @ u[:, ::-1].T)
    inv = np.array([[mu[e // d] if e % d == 0 else 0 for e in ds] for d in ds])
    assert np.array_equal(inv @ c @ inv.T, np.eye(m, dtype=int)[:, ::-1])
    assert np.allclose(b @ u, mangoldt[1:], rtol=0, atol=1e-13)
    reference = float(mangoldt[1:] @ mangoldt[1:][::-1])
    assert abs(b @ c @ b - reference) < 1e-12

    delta = np.log1p(1 / m)
    frequencies = log_d[:, None] - log_d
    assert np.array_equal(np.maximum(1 - abs(frequencies) / delta, 0), np.eye(m))
    rows = []
    for periods in (8, 64):
        height = 2 * pi * periods / delta

        response = sharp_response(frequencies, delta, height)
        for i, j in ((m-1, m-1), (m-1, m-2), (m//2, 1)):
            freq = float(frequencies[i, j])
            # Direct time integration of the even sinc-squared kernel.
            value = quad(lambda t: delta / pi * np.sinc(delta*t/(2*pi))**2,
                         0, height, weight="cos", wvar=freq,
                         epsabs=1e-11, limit=500)[0]
            assert abs(value - response[i, j]) < 1e-10
        recovered = [(response * np.exp(cj * frequencies)) @ b for cj in (0.25, 0.6)]
        approx = float(recovered[0] @ c @ recovered[1])
        rows.append(dict(periods=periods, approximation=approx, absolute_error=abs(approx-reference)))
    assert rows[-1]["absolute_error"] < rows[0]["absolute_error"]
    return dict(N=n, crt_cells=m*m, direct=reference, real_parts=[0.25, 0.6], finite_sinc=rows)


def compare_kernels(n):
    div, mu, mangoldt = arithmetic(n-1)
    log_d = np.log(np.arange(1, n))
    b = -np.array(mu[1:]) * log_d
    omega = log_d[:, None] - log_d
    direct = float(mangoldt[1:] @ mangoldt[1:][::-1])
    delta = np.log1p(1/(n-1))

    def correlation(kernel):
        coeff = np.r_[0, kernel @ b]
        ends = np.array([sum(coeff[d] for d in factors) for factors in div[1:]])
        return float(ends @ ends[::-1])

    sharp = [abs(correlation(sharp_response(omega, delta, 2*pi*j/delta))-direct) for j in (8,512)]
    gaussian = correlation(np.exp(-0.5*(8*(n-1)*omega)**2))
    assert abs(sharp[0]-47.28) < 0.01 and abs(sharp[1]-0.7439) < 0.0001
    assert abs(gaussian-direct) < 1e-8
    return dict(N=n, direct=direct, sinc_periods=[8, 512], sinc_absolute_errors=sharp,
                gaussian_full_frequency=gaussian, gaussian_absolute_error=abs(gaussian-direct))


def conditioning(m):
    ds = range(1, m + 1)
    a = [[Fraction(d, m)**(2*j+1) for d in ds] for j in range(m)]
    rhs = [row + [int(i == j) for j in range(m)] for i, row in enumerate(a)]
    rank, reduced = eliminate(rhs, m)
    norm = max(sum(abs(x) for x in row[m:]) for row in reduced)
    exact = max(map(sum, a)) * norm
    numer = prod(m*m + d*d for d in ds)
    closed = Fraction(m+1, 2) * max(Fraction(2*m*d*numer, (m*m+d*d)*factorial(m-d)*factorial(m+d))
                                       for d in ds)
    assert rank == m and exact == closed
    return dict(M=m, exact=str(exact), double_log10=float(2*np.log10(float(exact))))


def one_end(n):
    m = n-1
    div, mu, mangoldt = arithmetic(m)
    ds = np.arange(1, n)
    k = ceil(log(n)**2)
    basis = np.polynomial.chebyshev.chebvander(ds/m, 2*k-1)[:, 1::2]
    design = np.array([basis[np.asarray(factors)-1].sum(axis=0) for factors in div[1:]])
    t = 6 * (ds/n - 0.5)
    interior = (abs(t) < 1) & (np.gcd(ds, n) == 1)
    g = np.zeros(m)
    g[interior] = np.exp(1 - 1/(1-t[interior]**2)) * mangoldt[1:][interior]
    # Pivoted QR avoids using the SVD used for the archived table.
    coef, _, rank, _ = lstsq(design, g, lapack_driver="gelsy")
    residual = g - design @ coef
    assert rank == k and np.linalg.norm(design.T @ residual, np.inf) < 1e-6
    energy = float(residual @ residual / n)
    ratio = energy * log(n) * log(log(n))**2
    blocks = range(4*((m+7)//8), m-3, 4)
    occupied = sum(any(mu[j] for j in range(left+1, left+4)) for left in blocks)
    return dict(N=n, K=k, rank=int(rank), one_end_error=energy, ratio_to_threshold=ratio,
                full_four_step_blocks=len(blocks), occupied_squarefree=occupied)


if __name__ == "__main__":
    fits = [one_end(n) for n in (1000, 10000)]
    assert [round(f["ratio_to_threshold"], 2) for f in fits] == [20.49, 53.98]
    result = dict(readout=readout(32), kernels=compare_kernels(1000),
                  condition=[conditioning(m) for m in (1, 3, 5, 8)],
                  one_end=fits)
    (HERE / "interpolation.json").write_text(json.dumps(result, indent=2) + "\n")
