"""Exact histograms, rational enclosures for polynomial roots, and sampled trajectories."""
import csv
import json
import math
from fractions import Fraction
from pathlib import Path
import subprocess
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
US = tuple(map(Fraction, ("8", "4", "3", "2.5", "2", "1.5", "1.2", "1")))
TARGETS = (100000, 131072, 510510, 1000000, 1048576, 3000000, 9699690,
           10000000, 67108864, 99999990, 100000000)
CONTROLS = (100000, 1000000, 10000000, 100000000)


def cutoff(n, u):
    target = n ** u.denominator
    lo, hi = 1, n + 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid ** u.numerator <= target:
            lo = mid
        else:
            hi = mid
    return lo


def histograms():
    rows = [" ".join(map(str, (n, int(n in CONTROLS), *(cutoff(n, u) for u in US))))
            for n in TARGETS]
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "count"
        subprocess.run(["c++", "-std=c++17", "-O3", str(HERE / "trajectory_count.cpp"),
                        "-o", str(exe)], check=True)
        result = subprocess.run([str(exe), str(max(TARGETS))], input="\n".join(rows),
                                text=True, capture_output=True, check=True)
    for line in result.stdout.splitlines():
        n, world, i, *values = line.split()
        c = list(map(int, values))
        while c and not c[-1]:
            c.pop()
        yield int(n), world, US[int(i)], c


def certify(c, roots):
    # Taylor shift by Horner, with Gaussian rational coefficients.
    disks = []
    for root in roots:
        a, b = map(Fraction, (float(root.real), float(root.imag)))
        radius = Fraction(math.ceil((1 + abs(root)) * 100), 10**13)
        coeff = []
        for v in reversed(c):
            shifted = [(Fraction(v), Fraction(0))] + coeff
            for j, (h, k) in enumerate(coeff):
                s, t = shifted[j]
                shifted[j] = s + a*h - b*k, t + a*k + b*h
            coeff = shifted
        bound = sum((abs(h) + abs(k)) * radius**j for j, (h, k) in enumerate(coeff)
                    if j != 1)
        assert max(map(abs, coeff[1])) * radius > bound, (c, root)
        assert max(abs(a), abs(b)) > radius
        for other_a, other_b, other_radius in disks:
            assert max(abs(a - other_a), abs(b - other_b)) > radius + other_radius
        disks.append((a, b, radius))
    assert len(disks) == len(c) - 1
    return disks


def distance(r):
    return abs(r - min(1., max(0., r.real)))


def closest(roots, disks, to_segment):
    if not disks:
        return None
    squared = []
    for a, b, _ in disks:
        offset = a - min(1, max(0, a)) if to_segment else a
        squared.append(offset**2 + b**2)
    i = min(range(len(disks)), key=lambda j: (squared[j], -disks[j][1]))
    a, b, radius = disks[i]
    for j, (other_a, other_b, other_radius) in enumerate(disks):
        if j == i or (other_a == a and other_b == -b):
            continue
        # sqrt(squared[i]) + both radii < sqrt(squared[j]), with no rounding.
        margin = radius + other_radius
        gap = squared[j] - squared[i] - margin**2
        assert gap > 0 and gap**2 > 4*squared[i]*margin**2
    return roots[i]


def analyze(n, world, u, c):
    order = next(i for i, v in enumerate(c) if v)
    roots = sorted(np.roots(c[order:][::-1]), key=lambda r: (r.real, r.imag))
    disks = certify(c[order:], roots)
    radii = [float(radius) for _, _, radius in disks]
    nearest = closest(roots, disks, to_segment=True)
    origin = closest(roots, disks, to_segment=False)
    return dict(N=n, world=world, u=float(u), z=cutoff(n, u), coefficients=c,
                order=order, zeros=[[0., 0.]] * order + [[r.real, r.imag] for r in roots],
                radii=[0.] * order + radii,
                rho=None if nearest is None else distance(nearest),
                nearest=None if nearest is None else [nearest.real, nearest.imag],
                min_modulus=None if origin is None else abs(origin),
                nearest_origin=None if origin is None else [origin.real, origin.imag])


def plot(rows):
    worlds = ("true", "even_Omega")
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), layout="constrained")
    colors = plt.get_cmap("tab20")(np.linspace(0, .95, len(TARGETS)))
    for col, world in enumerate(worlds):
        for color, n in zip(colors, TARGETS):
            data = [r for r in rows if r["world"] == world and r["N"] == n]
            rho = [r["rho"] if r["rho"] is not None else np.nan for r in data]
            points = [complex(*r["nearest"]) if r["nearest"] else complex(np.nan,np.nan)
                      for r in data]
            axes[0,col].plot(range(len(US)), rho, ".-", lw=1.1, color=color, label=f"{n:,}")
            axes[1,col].plot(np.real(points), np.imag(points), ".-", lw=1.1, color=color)
            for idx, marker in ((0, "s"), (-1, "*")):
                axes[1,col].plot(points[idx].real, points[idx].imag, marker, color=color,
                                 markersize=6)
        top, bottom = axes[:,col]
        top.set(title=("All reflected primes", "Even total multiplicity")[col],
                ylabel=r"$\rho$ after deflation", yscale="log",
                xticks=range(len(US)), xticklabels=[f"{float(u):g}" for u in US], xlabel="u")
        bottom.set(xlabel="Real part (symmetric log scale)", ylabel="Imaginary part",
                   xscale="symlog")
        bottom.plot([0, 1], [0, 0], color="black", lw=2.2, alpha=.35, zorder=0)
        for ax in (top, bottom):
            ax.grid(alpha=.22)
    axes[0,0].legend(fontsize=7, ncol=2)
    fig.savefig(HERE / "trajectories.png", dpi=155)
    plt.close(fig)


def plot_all_roots(rows):
    worlds = ("true", "even_Omega")
    colors = plt.get_cmap("tab20")(np.linspace(0, .95, len(TARGETS)))
    fig, axes = plt.subplots(2, 2, figsize=(11, 7), sharex=True, sharey="row",
                             layout="constrained")
    for col, world in enumerate(worlds):
        axes[0,col].set_title(("All reflected primes", "Even total multiplicity")[col])
        for ni, (color, n) in enumerate(zip(colors, TARGETS)):
            data = [r for r in rows if r["world"] == world and r["N"] == n]
            for i, record in enumerate(data):
                roots = np.asarray(record["zeros"])
                x = i + .4 * (ni / (len(TARGETS)-1) - .5)
                for component in (0, 1):
                    axes[component,col].scatter(np.full(len(roots), x), roots[:,component],
                                                 color=color, s=12, alpha=.8, linewidths=0)
        for ax, label in zip(axes[:,col], ("Real part", "Imaginary part")):
            ax.set(yscale="symlog", ylabel=label, xticks=range(len(US)),
                   xticklabels=[f"{float(u):g}" for u in US])
            ax.axhline(0, color="grey", lw=.65)
            ax.grid(alpha=.22)
        axes[1,col].set_xlabel("u")
    fig.savefig(HERE / "all-roots.png", dpi=150)
    plt.close(fig)


def check_histograms(rows, n):
    # Independent multiples sieve: each prime power flips the total parity.
    prime = np.ones(n + 1, dtype=bool)
    prime[:2] = False
    for p in range(2, math.isqrt(n) + 1):
        if prime[p]:
            prime[p*p::p] = False
    primes = np.flatnonzero(prime)
    parity = np.zeros(n + 1, dtype=np.uint8)
    for p in map(int, primes):
        power = p
        while power <= n:
            parity[power::power] ^= 1
            power *= p
    comp = n - primes[primes <= n - 2]
    distinct = np.zeros(n + 1, dtype=np.uint8)
    previous = 0
    for u in US:
        end = int(np.searchsorted(primes, cutoff(n, u), side="right"))
        for p in primes[previous:end]:
            distinct[p::p] += 1
        previous = end
        counts = {"true": distinct[comp], "even_Omega": distinct[comp[parity[comp] == 0]],
                  "integers": distinct[1:]}
        for world, sample in counts.items():
            saved = next(r for r in rows if (r["N"], r["u"], r["world"]) == (n, float(u), world))
            assert np.bincount(sample).tolist() == saved["coefficients"]


def main():
    rows = [analyze(*entry) for entry in histograms()]
    for n in (100000, 1000000):
        check_histograms(rows, n)
    for n in TARGETS:
        for world in ("true", "even_Omega", "integers"):
            totals = {sum(r["coefficients"]) for r in rows if r["N"] == n and r["world"] == world}
            assert len(totals) <= 1
            if world == "integers" and totals:
                assert totals == {n}
    records = (json.dumps(row, allow_nan=False) for row in rows)
    (HERE / "zeros.json").write_text("[\n  " + ",\n  ".join(records) + "\n]\n")
    with (HERE / "nearest.csv").open("w", newline="") as stream:
        out = csv.writer(stream)
        out.writerow(("N", "world", "u", "z", "order", "rho", "nearest_re", "nearest_im",
                      "min_modulus", "origin_re", "origin_im"))
        for r in rows:
            out.writerow([r[k] for k in ("N", "world", "u", "z", "order", "rho")]
                         + (r["nearest"] or ["", ""]) + [r["min_modulus"]]
                         + (r["nearest_origin"] or ["", ""]))
    plot(rows)
    plot_all_roots(rows)


if __name__ == "__main__":
    main()
