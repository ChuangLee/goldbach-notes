"""Reproduce the two T15 tables. All correlations are ordered."""

import csv
import math
from pathlib import Path

import numpy as np
from scipy.special import gammaln, sici
from scipy.sparse import csr_matrix


OUT = Path(__file__).resolve().parent
TARGETS = (1000, 10000, 30030, 100000)
WIDTHS = (0.25, 1, 2, 4, 8)
CUTOFF = 12


def arithmetic_tables(limit):
    prime = np.ones(limit + 1, dtype=bool)
    prime[:2] = False
    for p in range(2, math.isqrt(limit) + 1):
        if prime[p]:
            prime[p * p :: p] = False
    mu = np.ones(limit + 1, dtype=np.int8)
    mangoldt = np.zeros(limit + 1)
    for p in map(int, np.flatnonzero(prime)):
        mu[p::p] *= -1
        mu[p * p :: p * p] = 0
        power = p
        while power <= limit:
            mangoldt[power] = math.log(p)
            power *= p
    coeff = np.zeros(limit + 1)
    coeff[1:] = -mu[1:] * np.log(np.arange(1, limit + 1))
    return coeff, mangoldt


def divisor_sum(coeff):
    values = np.zeros_like(coeff)
    for d in np.flatnonzero(coeff):
        values[d::d] += coeff[d]
    return values[1:]


def gaussian_coeff(coeff, height):
    # Fourier transform of the Gaussian, evaluated near the integer diagonal.
    limit = len(coeff) - 1
    index = np.arange(1, limit + 1)
    answer = np.zeros_like(coeff)
    radius = min(limit - 1, math.ceil(limit * math.expm1(CUTOFF / height)))
    for offset in range(-radius, radius + 1):
        d = index[max(0, -offset) : min(limit, limit - offset)]
        m = d + offset
        distance = height * np.log1p(-offset / m)
        keep = np.abs(distance) <= CUTOFF
        answer[d[keep]] += coeff[m[keep]] * np.exp(-0.5 * distance[keep] ** 2)
    return answer


def center_weight(target):
    a = np.arange(1, target)
    x = 6 * (a / target - 0.5)
    weight = np.zeros(target - 1)
    interior = (np.abs(x) < 1) & (np.gcd(a, target) == 1)
    weight[interior] = np.exp(1 - 1 / (1 - x[interior] ** 2))
    return weight


def counts(values, target):
    weighted = center_weight(target) * values
    return np.sum(values * values[::-1]), np.sum(weighted * weighted[::-1]) / target


def one_end_fit(reference, target):
    # Odd Chebyshev polynomials span the same space as the odd monomials.
    # Build (1_{d divides a}) using the quotient within each divisor's column.
    limit = target - 1
    d = np.arange(1, target)
    multiples = limit // d
    columns = np.repeat(d, multiples)
    starts = np.cumsum(multiples) - multiples
    quotients = np.arange(len(columns)) - np.repeat(starts, multiples) + 1
    rows = columns * quotients - 1
    incidence = csr_matrix((np.ones(len(rows)), (rows, columns - 1)), shape=(limit, limit))
    k = math.ceil(math.log(target) ** 2)
    basis = np.cos(np.outer(np.arccos(d / limit), 2 * np.arange(k) + 1))
    design = incidence @ basis
    del basis
    g = center_weight(target) * reference
    coef, _, rank, singular = np.linalg.lstsq(design, g, rcond=None)
    residual = g - design @ coef
    energy = np.sum(residual**2) / target
    check = np.max(np.abs(design.T @ residual)) / (singular[0] * np.linalg.norm(g))
    assert rank == k and check < 1e-10
    threshold = 1 / (math.log(math.log(target)) ** 2 * math.log(target))
    return (target, k, energy, threshold, energy / threshold,
            singular[0] / singular[-1], check)


def time_quadrature(coeff, height, real_part):
    # Direct trapezoidal integration on Re z = real_part; no log-distance kernel.
    d = np.arange(1, len(coeff))
    step = 0.25
    t = np.arange(-CUTOFF * height, CUTOFF * height + step / 2, step)
    mass = step * np.exp(-0.5 * (t / height) ** 2) / (math.sqrt(2 * math.pi) * height)
    mass[[0, -1]] *= 0.5
    powers = np.exp(np.outer(real_part + 1j * t, np.log(d)))
    series = (1 / powers) @ coeff[1:]
    recovered = (mass * series) @ powers
    result = np.zeros(len(coeff), dtype=complex)
    result[1:] = recovered
    endpoints = divisor_sum(result)
    return np.sum(endpoints * endpoints[::-1])


def sinc_cutoff(coeff, periods):
    # Exact frequency response of K_delta on [-2*pi*periods/delta, +...].
    # Integrate (1-cos(u))*cos(y*u)/u^2 using the sine integral.
    limit = len(coeff) - 1
    delta = math.log1p(1 / limit)
    radius = 2 * math.pi * periods
    d = np.arange(1, limit + 1)
    log_nodes = np.log(d)

    def primitive(y):
        x = radius * y
        return y * sici(x)[0] - 2 * np.sin(x / 2) ** 2 / radius

    projected = np.zeros_like(coeff)
    for start in range(0, limit, 32):
        batch = d[start : start + 32]
        y = (np.log(batch)[:, None] - log_nodes) / delta
        kernel = (primitive(y + 1) + primitive(y - 1) - 2 * primitive(y)) / math.pi
        projected[batch] = kernel @ coeff[1:]
    return divisor_sum(projected)


def log_condition(limit):
    # Exact infinity-norm formula, evaluated as logs before exponentiating.
    d = np.arange(1, limit + 1, dtype=float)
    log_product = 2 * limit * math.log(limit) + np.log1p((d / limit) ** 2).sum()
    log_row_norm = (np.log(2 * limit * d) + log_product - np.log(limit**2 + d**2)
                    - gammaln(limit - d + 1) - gammaln(limit + d + 1))
    return (math.log((limit + 1) / 2) + log_row_norm.max()) / math.log(10)


def write_rows(name, header, rows):
    with (OUT / name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def main():
    coeff, mangoldt = arithmetic_tables(max(TARGETS) - 1)
    # Check the literal vertical integral, including the sign of its phase.
    for real_part in (0, 2):
        result = time_quadrature(coeff[:32], 8 * 31, real_part)
        actual = counts(mangoldt[1:32], 32)[0]
        assert abs(result - actual) < 1e-9
        print(f"N=32, Re z={real_part}, direct contour error {abs(result - actual):.3g}")

    sharp_rows = []
    for n in (32, 1000, 2000):
        true_r, _ = counts(mangoldt[1:n], n)
        errors = []
        for periods in (8, 64, 512):
            recovered = sinc_cutoff(coeff[:n], periods)
            r, _ = counts(recovered, n)
            errors.append(abs(r - true_r))
            sharp_rows.append((n, periods, 2 * math.pi * periods / math.log1p(1 / (n - 1)),
                               r, true_r, errors[-1]))
        assert errors[-1] < errors[0] / 30
    write_rows("sinc-cutoff.csv", ("N", "periods", "T", "R_truncated",
               "R_reference", "R_absolute_error"), sharp_rows)

    rows = []
    fits = []
    for n in TARGETS:
        reference = mangoldt[1:n]
        exact = divisor_sum(coeff[:n])
        assert np.max(np.abs(exact - reference)) < 2e-13
        true_r, true_g = counts(reference, n)
        for ratio in WIDTHS:
            recovered = divisor_sum(gaussian_coeff(coeff[:n], ratio * (n - 1)))
            r, g = counts(recovered, n)
            rows.append((n, ratio, true_r, r, abs(r - true_r), true_g, g,
                         abs(g - true_g), np.max(np.abs(recovered - reference))))
        assert abs(r - true_r) < 5e-8 and abs(g - true_g) < 1e-11
        fits.append(one_end_fit(reference, n))
    write_rows("recovery.csv", ("N", "H_over_M", "R_reference", "R_filtered",
               "R_absolute_error", "G_reference", "G_filtered", "G_absolute_error",
               "max_endpoint_error"), rows)
    write_rows("one-end.csv", ("N", "K", "E_K", "threshold", "E_over_threshold",
               "design_kappa_2", "normal_equation_residual"), fits)

    for m in (3, 5, 8):
        nodes = np.arange(1, m + 1) / m
        matrix = nodes ** (2 * np.arange(m)[:, None] + 1)
        assert abs(log_condition(m) - np.log10(np.linalg.cond(matrix, np.inf))) < 1e-8
    rows = []
    for n in (10, 32, 100, *TARGETS):
        log_norm = log_condition(n - 1)
        rows.append((n, n - 1, log_norm, 2 * log_norm, log_norm / (n - 1)))
    write_rows("conditioning.csv", ("N", "M", "log10_kappa_inf",
               "log10_kappa_inf_tensor", "log10_kappa_inf_over_M"), rows)
    print(f"{len(sharp_rows)} sinc and {len(TARGETS) * len(WIDTHS)} Gaussian recovery rows, "
          f"{len(rows)} condition numbers, {len(fits)} one-end fits")


if __name__ == "__main__":
    main()
