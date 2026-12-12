"""Nearest limiting zero of Phi for fixed u. Numerical winding counts, not enclosures."""
import csv
from fractions import Fraction as Q
from math import ceil, factorial
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root
from scipy.special import roots_legendre

HERE = Path(__file__).resolve().parent
GRID = (1, 1.000001, 1.001, 1.01, 1.05, 1.1, 1.2, 1.26, 1.27, 1.5, 1.9, 1.99, 2,
        2.000001, 2.00001, 2.0001, 2.0006, 2.0007, 2.001, 2.01, 2.05, 2.1, 2.2, 2.48, 2.49, 2.5, 3, 4, 8)


def prepare(u, nodes):
    # g_j is the j-fold convolution of 1(t>=1)/t. Only t>=j is used.
    v, weights = roots_legendre(nodes)
    v = (v + 1) / 2
    weights = weights / 2
    g = {1: lambda t: 1 / t}
    gp = {1: lambda t: -1 / t**2}
    blocks = []
    for j in range(1, ceil(u)):
        if j >= 2:
            def equation(t, state, j=j):
                return (j * g[j-1](t-1) - state) / t
            solution = solve_ivp(equation, (j, u), [0.], method="DOP853",
                                 rtol=2e-13, atol=1e-14, dense_output=True)
            assert solution.success
            g[j] = lambda t, sol=solution.sol: sol(t)[0]
            gp[j] = lambda t, j=j: (j*g[j-1](t-1) - g[j](t)) / t
        b = u - j
        h = b * v**12
        t = u - h
        gpp = 2/t**3 if j == 1 else (j*gp[j-1](t-1) - 2*gp[j](t)) / t
        blocks.append((j, b, np.log(h), weights * (12*b*v**11) * gpp))

    def value(y):
        y = complex(y)
        total = u**(y-1) * y * (y+1)
        for j, b, logh, weighted in blocks:
            integral = np.dot(np.exp((y+1)*logh), weighted)
            if j == 1:
                integral += b**y * (y+1) - b**(y+1)
            if j == 2:
                integral += b**(y+1)
            total += (1-y)**j / factorial(j) * integral
        return total
    return value


def roots_inside(value, samples, radius):
    angle = 2*np.pi*np.arange(samples)/samples
    contour = radius * np.exp(1j*angle)
    values = np.array([value(z) for z in contour])
    increments = np.angle(np.roll(values, -1) / values)
    count = int(round(sum(increments)/(2*np.pi)))
    assert np.max(abs(increments)) < 1 and count >= 0
    # z f'/f on a periodic contour, evaluated by Fourier differentiation.
    freq = np.fft.fftfreq(samples, d=1/samples)
    logarithmic = np.fft.ifft(freq*np.fft.fft(values)) / values
    powers = [np.mean(contour**k * logarithmic) for k in range(1, count+1)]
    coeff = [1.]
    for k in range(1, count+1):
        coeff.append(-sum(coeff[k-i]*powers[i-1] for i in range(1, k+1))/k)
    out = []
    for z in np.roots(coeff):
        def eq(pair):
            val = value(complex(*pair))
            return [val.real, val.imag]
        sol = root(eq, [z.real, z.imag], tol=1e-11)
        w = complex(*sol.x)
        assert abs(value(w)) < 5e-10 and abs(w) < radius
        assert all(abs(w - old) > 1e-5 for old in out)
        out.append(w)
    return out


def evaluate(u, nodes, samples):
    if u == 1:
        return 0j, 1
    value = prepare(u, nodes)
    # Include the fixed Euler-product root -1 separately. The slightly
    # enlarged contour avoids ambiguity at the unit circle.
    roots = roots_inside(value, samples, 1.017)
    choices = [-1+0j, *roots]
    best = min((z for z in choices if z.imag >= -1e-8), key=abs)
    return best, sum(abs(z) < 1 - 1e-7 for z in roots)


def check_u2():
    # Finite rational bounds in the univalence proof on |y| <= 3/5.
    c = sum(Q(1, 2**k*k) for k in range(1, 65))  # error < 2^-64
    def exp_coeff(k):
        return c**k/factorial(k) if k >= 0 else 0
    def series_coeff(k):
        if k < 0:
            return 0
        return sum(Q((-1)**k, 2**j*j**(k+1)) for j in range(2, 65))
    bounds = (112, 779, 362, 38, 26, 6, 5, 2)
    for k, upper in enumerate(bounds, 2):
        v = (exp_coeff(k-1) + exp_coeff(k-2) + series_coeff(k-1)
             - series_coeff(k-3) - (Q(3, 2) if k == 2 else 0))
        assert abs(v) + Q(1, 10**12) < Q(upper, 1000)
    for y, lo, hi in ((Q(-56,100), Q(-16,1000), Q(-15,1000)),
                      (Q(-55,100), Q(48,10000), Q(51,10000))):
        e = sum((c*y)**k/factorial(k) for k in range(16))
        v = ((y+y*y)*e + (1-y*y) + (y-y*y)/2
             + (y-y**3)*sum(1/(2**k*(k+y)) for k in range(2, 65)))
        assert lo + Q(1, 10**12) < v < hi - Q(1, 10**12)


def branch_events(nodes):
    def equal_distance(v):
        u, a, b = v
        z = complex(a, b)
        value = prepare(u, nodes)
        on_pair = value(z)
        return [on_pair.real, on_pair.imag, value(-abs(z)).real]

    def double_root(v):
        u, y = v
        value = prepare(u, nodes)
        step = 1e-6
        return [value(y).real, value(y + step*1j).imag / step]

    def unit_circle(v):
        u, angle = v
        on_pair = prepare(u, nodes)(np.exp(1j*angle))
        return [on_pair.real, on_pair.imag]

    events = []
    for equation, guess in ((equal_distance, [1.25, .24, .75]),
                            (double_root, [2.0005, -.68]),
                            (unit_circle, [2.45, 2.14])):
        sol = root(equation, guess, tol=1e-11)
        assert sol.success and max(abs(np.asarray(equation(sol.x)))) < 1e-8
        events.append(sol.x)
    return events


def plot_results(table):
    u, re, im, radius, _ = np.asarray(table).T
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    axes[0].plot(u, radius, ".-", lw=1.1)
    axes[0].set(xlabel="u", ylabel="Distance to the origin", xscale="log",
                xticks=[1, 1.5, 2, 3, 4, 8], xticklabels=["1", "1.5", "2", "3", "4", "8"])
    axes[0].xaxis.set_minor_formatter(NullFormatter())
    axes[0].axvline(2, ls=":", lw=1, color="grey")
    close = abs(u-2) < .02
    axes[1].plot(u[close]-2, re[close], ".-", label="Real part")
    axes[1].plot(u[close]-2, im[close], ".-", label="Absolute imaginary part")
    axes[1].set_xscale("symlog", linthresh=1e-6)
    axes[1].set(xlabel="u − 2", ylabel="Closest root near u = 2",
                xticks=[-.01, -.0001, 0, .000001, .0001, .01],
                xticklabels=["−0.01", "−10⁻⁴", "0", "10⁻⁶", "10⁻⁴", "0.01"])
    axes[1].legend()
    for ax in axes:
        ax.grid(alpha=.25)
    fig.savefig(HERE / "integer-limit.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    check_u2()
    table = []
    with (HERE / "integer-limit.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("u", "nearest_re", "nearest_im", "distance", "strictly_inside_unit"))
        for u in GRID:
            a, count_a = evaluate(u, 64, 2048)
            b, count_b = evaluate(u, 112, 4096)
            assert abs(a-b) < 2e-8 and count_a == count_b, (u, a, b, count_a, count_b)
            table.append((u, b.real, abs(b.imag), abs(b), count_b))
            writer.writerow(table[-1])
    plot_results(table)
    for first, second in zip(branch_events(64), branch_events(112)):
        assert max(abs(first - second)) < 2e-8
        print("u = %.9f" % second[0], "root parameters:", second[1:])
