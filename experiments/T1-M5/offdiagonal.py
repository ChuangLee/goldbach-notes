"""对 N=2p 用全部特征的 FFT 和显式公式修正恢复完整的零点统计量。"""

import csv
import math
import sys
from pathlib import Path

import numpy as np
from scipy.special import digamma, roots_legendre

HERE = Path(__file__).resolve().parent
E3 = HERE.parent / "E3-character-energy"
sys.dont_write_bytecode = True
sys.path.insert(0, str(E3))
from energy import C2, Units, bump, data_for, mangoldt


def weight(u):
    return bump(6 * u - 3)


def is_prime(n):
    return n >= 2 and all(n % divisor != 0 for divisor in range(2, math.isqrt(n) + 1))


def quadrature(order):
    nodes, gauss = roots_legendre(order)
    u = 0.5 + nodes / 6
    mass = gauss * bump(nodes) / 6
    c_w = np.dot(mass, bump(nodes))
    kappa = np.sum(np.outer(mass, mass) / (u[:, None] + u))

    # H(x) = exp(x/2) ∫w(u)w(exp(x)u)du，在 log 2 处及以外取零。
    end = 2 * math.log(2)
    y = (nodes + 1) * end / 2
    ratio = np.exp(y / 2)
    lo = 1 / 3
    width = (2 / 3) / ratio - lo
    v = lo + width[:, None] * (1 + nodes) / 2
    corr = np.sqrt(ratio) * width / 2 * ((weight(v) * weight(ratio[:, None] * v)) @ gauss)
    psi = []
    for z in (0.25, 0.75):
        finite = (end / 2) * np.dot(gauss, np.exp(-z * y) * (c_w - corr) / -np.expm1(-y))
        series = np.arange(80) + z
        tail = c_w * np.sum(np.exp(-end * series) / series)
        psi.append(c_w * digamma(z) + finite + tail)
    np.testing.assert_allclose(psi[1] - psi[0], kappa, rtol=0, atol=2e-13)
    return u, mass, (mass.sum() ** 2, c_w, kappa, *psi)


def check_gamma_integrals(u, mass, constants):
    # 直接积实轴上的 digamma，独立检验物理空间的 H 核算法。
    step = 1 / 16
    ordinates = np.arange(0, 800 + step, step)
    mellin = np.empty(len(ordinates), dtype=complex)
    for start in range(0, len(ordinates), 256):
        block = slice(start, start + 256)
        mellin[block] = np.exp(1j * np.outer(ordinates[block], np.log(u))) @ (mass / np.sqrt(u))
    for z, expected in zip((0.25, 0.75), constants[-2:]):
        integrand = abs(mellin) ** 2 * digamma(z + 0.5j * ordinates).real
        integral = np.trapezoid(integrand, ordinates) / math.pi
        np.testing.assert_allclose(integral, expected, rtol=0, atol=3e-13)


def signed_mean(values, odd, n):
    energy = np.abs(values) ** 2
    return (energy[1:][~odd[1:]].sum() - energy[odd].sum()) / n


def write_rows(name, rows):
    with (HERE / name).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def measure(p, lam, prime_mask, u, mass, constants):
    n = 2 * p
    phi = p - 1
    theta = phi / n
    i_sq, c_w, kappa, psi_even, psi_odd = constants
    group, residues, locations, partner = data_for(n, lam)
    w = weight(residues / n)
    a = lam[residues] * w / math.sqrt(n)
    amplitudes = group.transform(locations, a)
    g = np.dot(a, partner * w / math.sqrt(n))
    principal = abs(amplitudes[0]) ** 2 / n
    z_fft = signed_mean(amplitudes, group.odd, n)
    np.testing.assert_allclose(principal + z_fft, theta * g, rtol=0, atol=3e-14)

    # 非主特征的 B 等于 A 加上平凡零点积分和缺失的 2 的幂。
    indices = np.arange(phi, dtype=np.int64)
    trivial = []
    for parity in (0, 1):
        kernel = (n * u) ** -parity / (1 - (n * u) ** -2)
        trivial.append(np.dot(mass / u, kernel) / math.sqrt(n))
    correction = np.where(group.odd, trivial[1], trivial[0]).astype(complex)
    primitive_group = Units(p)
    for exponent in range(1, n.bit_length()):
        power = 2 ** exponent
        if n < 3 * power < 2 * n:
            index = int(primitive_group.locations(np.array([power]))[0])
            phase = np.exp((2j * np.pi / phi) * ((indices * index) % phi))
            correction += math.log(2) * weight(power / n) * phase / math.sqrt(n)
    spectral = amplitudes + correction
    z = signed_mean(spectral, group.odd, n)
    h_even = c_w * math.log(p / math.pi) + psi_even
    h_odd = c_w * math.log(p / math.pi) + psi_odd
    diag = ((phi // 2 - 1) * h_even - (phi // 2) * h_odd) / n
    identity = -theta * kappa / 2 + (c_w * math.log(math.pi / p) - psi_even) / n
    np.testing.assert_allclose(diag, identity, rtol=0, atol=2e-14)
    higher = ~prime_mask[residues] | ~prime_mask[n - residues]
    proper_powers = np.dot(a[higher], partner[higher] * w[higher] / math.sqrt(n))
    self_pair = float(weight(0.5)) ** 2 * math.log(p) ** 2 / n
    threshold = -principal - (z_fft - z) - diag + theta * (proper_powers - self_pair)
    # 包括非单位 p+p 的直接素数卷积，检验有限门槛的符号。
    primes = np.flatnonzero(prime_mask[:n])
    left = primes[prime_mask[n - primes]]
    right = n - left
    prime_mass = np.dot(np.log(left) * weight(left / n), np.log(right) * weight(right / n)) / n
    np.testing.assert_allclose(z - diag - threshold, theta * prime_mass, rtol=0, atol=3e-14)
    series = 2 * C2 * (p - 1) / (p - 2)
    predicted = c_w * theta * series - i_sq
    row = dict(p=p, N=n, phi=phi, G=g, principal=principal, Z_from_A=z_fft, Z=z,
               Z_diag=diag, Z_off=z - diag, Z_HL=predicted, Z_off_HL=predicted - diag,
               Z_off_HL_asymptotic=predicted + theta * kappa / 2,
               threshold_asymptotic=-i_sq + theta * kappa / 2,
               threshold_exact=threshold, proper_powers=proper_powers,
               omitted_prime_self_pair=self_pair, prime_window_mass=prime_mass,
               Z_minus_Z_from_A=z - z_fft, HL_error=z - predicted)
    return row, spectral


def zero_check(spectral, u, mass, constants):
    zeros = np.genfromtxt(E3 / "zeros.csv", delimiter=",", names=True)
    assert np.all(zeros["g"] == 11) and set(zeros["k"]) == {1, 2, 17}
    _, c_w, _, psi_even, psi_odd = constants
    rows = []
    for k in (1, 2, 17):
        gamma = zeros["gamma"][zeros["k"] == k]
        assert np.max(abs(gamma)) < 360 and gamma.min() < -359 and gamma.max() > 359
        W = np.exp(1j * np.outer(gamma, np.log(u))) @ (mass / np.sqrt(u))
        truncated = np.vdot(W, W).real
        formula = c_w * math.log(10009 / math.pi) + (psi_even, psi_odd)[k % 2]
        b_cut = -np.dot(np.exp(1j * gamma * math.log(20018)), W)
        rows.append(dict(k=k, count=len(gamma), diagonal_at_360=truncated,
                         diagonal_formula=formula, formula_minus_cut=formula - truncated,
                         abs_B_minus_B360=abs(spectral[k] - b_cut)))
        assert abs(truncated - formula) < 1e-9 and abs(spectral[k] - b_cut) < 2e-5
    return rows


def main():
    # 固定网格后，各取不小于起点的第一个素数，并涵盖 E3 的导子。
    starts = (9400, 9600, 9800, 10000, 10008, 10200, 10400, 10600)
    primes = []
    for start in starts:
        p = start
        while not is_prime(p):
            p += 1
        primes.append(p)
    lam = mangoldt(4 * max(primes) // 3)
    prime_mask = np.array([is_prime(m) for m in range(2 * max(primes) + 1)])
    u, mass, constants = quadrature(320)
    np.testing.assert_allclose(constants, quadrature(192)[2], rtol=0, atol=3e-13)
    check_gamma_integrals(u, mass, constants)
    print("I_w^2, c_w, kappa, Psi_0, Psi_1:", *[f"{v:.14g}" for v in constants])
    rows = []
    for p in primes:
        row, spectral = measure(p, lam, prime_mask, u, mass, constants)
        rows.append(row)
        if p == 10009:
            write_rows("zero_check.csv", zero_check(spectral, u, mass, constants))
        print(f"{row['N']:5d}  {row['Z']:.9f}  {row['Z_diag']:.9f}  "
              f"{row['Z_off']:.9f}  {row['Z_off_HL']:.9f}  {row['HL_error']:+.9f}")
    write_rows("results.csv", rows)


if __name__ == "__main__":
    main()
