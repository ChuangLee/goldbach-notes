"""Recompute the finite zero sums, FFTs and corrections. Output goes to stdout."""
import argparse
import math
import sys
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre

E3 = Path(__file__).resolve().parents[1] / "E3-character-energy"
sys.dont_write_bytecode = True
sys.path.insert(0, str(E3))
from energy import Units, bump, data_for, mangoldt


def zero_terms(gamma, n, radius, order):
    x, weights = roots_legendre(order)
    u = 0.5 + radius * x
    mass = radius * weights * bump(x)
    phases = np.exp(1j * np.outer(gamma, np.log(n * u)))
    return -(phases @ (mass / np.sqrt(u))), u, mass


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp40", type=Path, help="optional fresh two-sided GP run up to 40")
    args = parser.parse_args()
    zeros = np.genfromtxt(E3 / "zeros.csv", delimiter=",", names=True)
    if args.gp40:
        fresh = np.genfromtxt(args.gp40, delimiter=",", names=True)
        overlap = zeros[np.abs(zeros["gamma"]) <= 40]
        for field in ("k", "g", "gamma"):
            np.testing.assert_allclose(fresh[field], overlap[field], rtol=0, atol=1e-12)
        print(f"GP overlap: {len(overlap)} signed ordinates")

    p = 10009
    n = 2 * p
    lam = mangoldt(2 * n // 3)
    group, residues, idx, _ = data_for(n, lam)
    primitive = Units(p)
    assert np.all(zeros["g"] == 11) and primitive.locations(np.array([11]))[0] == 1
    powers = np.array([2**j for j in range(1, n.bit_length()) if n <= 3 * 2**j <= 2 * n])
    assert powers.tolist() == [8192]
    scale = math.log(n) / math.sqrt(n)
    print(f"N={n}, log(N)/sqrt(N)={scale:.10g}")
    print("radius k T count A B_T trivial E_2 raw raw/scale corrected quadrature_diff")
    for radius in (3 / 20, 1 / 6):
        coeff = lam[residues] * bump((residues / n - 0.5) / radius) / math.sqrt(n)
        amplitudes = group.transform(idx, coeff)
        diagonal = {}
        for k in (1, 2, 17):
            gamma = zeros["gamma"][zeros["k"] == k]
            terms, u, mass = zero_terms(gamma, n, radius, 384)
            coarse, _, _ = zero_terms(gamma, n, radius, 256)
            exponent = (k * primitive.locations(powers)) % (p - 1)
            phases = np.exp(2j * np.pi * exponent / (p - 1))
            euler = np.dot(phases, bump((powers / n - 0.5) / radius)) * math.log(2) / math.sqrt(n)
            trivial = -np.dot(mass / u, (n * u)**(-(k % 2)) / (1 - (n * u)**-2)) / math.sqrt(n)
            a = amplitudes[k]
            diagonal[k] = np.vdot(terms, terms).real
            print(f"k={k} |trivial-E_2|={abs(trivial-euler):.9g}")
            for height in (180, 360):
                take = np.abs(gamma) <= height
                b = terms[take].sum()
                raw = abs(a - b)
                corrected = abs(a - (b + trivial - euler))
                quad_diff = abs(b - coarse[take].sum())
                print(f"{radius:.6f} {k} {height} {take.sum()} {a:.9f} {b:.9f} "
                      f"{trivial:.6g} {euler:.8f} {raw:.6g} {raw/scale:.6g} "
                      f"{corrected:.6g} {quad_diff:.3g}")
        parity_constant = np.sum(np.outer(mass, mass) / (u[:, None] + u))
        print(f"K_w={parity_constant:.12g}, diag_2(360)-diag_1(360)="
              f"{diagonal[2]-diagonal[1]:.12g}")


if __name__ == "__main__":
    main()
