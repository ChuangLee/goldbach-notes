"""Recompute exact counts, integer controls and locally corrected curvatures."""
import csv
import json
import math
from fractions import Fraction
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.special import polygamma

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "T21-factor-polynomial"
TARGETS = (100000, 131072, 510510, 1000000, 1048576, 3000000, 9699690,
           10000000, 67108864, 99999990, 100000000)
US = tuple(Fraction(t) for t in ("8", "4", "3", "2", "1.5", "1"))


def cutoff(n, u):
    low, high = 1, n + 1
    while low + 1 < high:
        mid = (low + high) // 2
        if mid ** u.numerator <= n ** u.denominator:
            low = mid
        else:
            high = mid
    return low


def count():
    rows = [f"{n} {cutoff(n, u)} {index}"
            for n in TARGETS for index, u in enumerate(US)]
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "count"
        subprocess.run(["c++", "-std=c++17", "-O3",
                        str(HERE / "count.cpp"), "-o", str(exe)], check=True)
        result = subprocess.run([str(exe)], input="\n".join(rows),
                                text=True, capture_output=True, check=True)
    data = {}
    for line in result.stdout.splitlines():
        n, world, idx, *values = line.split()
        c = list(map(int, values))
        while c[-1] == 0:
            c.pop()
        data[int(n), US[int(idx)], world] = c
    return data


def prime_list(n):
    odd = np.ones((n + 1) // 2, dtype=bool)
    odd[0] = False
    for p in range(3, math.isqrt(n) + 1, 2):
        if odd[p // 2]:
            odd[p*p//2::p] = False
    return np.concatenate(([2], 2*np.flatnonzero(odd) + 1))


def multiply_linear(odds, degree):
    # Positive convolutions avoid cancellation near the last nonzero layer.
    result = np.ones(1)
    for start in range(0, len(odds), 32768):
        block = odds[start:start + 32768]
        size = 1 << (len(block) - 1).bit_length()
        rows = np.zeros((size, 2))
        rows[:, 0] = 1
        rows[:len(block), 1] = block
        while len(rows) > 1:
            left, right = rows[::2], rows[1::2]
            width = min(degree + 1, 2 * rows.shape[1] - 1)
            merged = np.zeros((len(left), width))
            for j in range(min(left.shape[1], width)):
                end = min(right.shape[1], width - j)
                merged[:, j:j+end] += left[:, j, None] * right[:, :end]
            rows = merged
        result = np.convolve(result, rows[0])[:degree+1]
    return np.pad(result, (0, degree + 1 - len(result)))


def curvature(seq, k):
    if not 0 < k < len(seq) - 1 or min(seq[k-1:k+2]) <= 0:
        return None
    return math.log(seq[k]**2 / (seq[k-1] * seq[k+1]))


def sd(n, k, primes, local=False):
    # Infinite second-derivative sum truncated at 10^6; omitted tail < 1/(10^6-2).
    H = math.log(math.log(n))
    if k == 1:
        return math.log(n / (math.log(n)*H))
    r = (k-1)/H
    p = primes[:primes.searchsorted(10**6, side="right")]
    if local:
        active = p[(p <= n) & (n % p != 0)]
        denom = np.concatenate((active-2+r, p[p > n]-1+r))
    else:
        denom = p-1+r
    second = float(polygamma(1, 1+r) + np.sum(1/denom**2))
    return math.log(k/(k-1)) + second/H**2


def display(values):
    return " ".join("·" if x is None else f"{x:.4f}" for x in values) or "—"


def plot_endpoint(rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MultipleLocator

    fig, axis = plt.subplots(figsize=(7.1, 4), layout="constrained")
    groups = [(set((131072, 1048576, 67108864)), "Powers of 2", "#2a6185", "o"),
              (set((510510, 9699690)), "Primorials", "#995729", "s"),
              (set((100000, 1000000, 10000000, 100000000)), "Powers of 10", "#377a62", "^"),
              (set((3000000, 99999990)), "Other multiples of 3", "#674c83", "D")]
    for targets, label, color, marker in groups:
        points = [(math.log(math.log(row[0])), row[7]) for row in rows
                  if row[0] in targets and row[1] == 1 and row[3] == 2]
        x, y = zip(*points)
        axis.scatter(x, y, label=label, color=color, marker=marker, s=43)
    axis.axhline(math.log(2), color=".4", ls=":", lw=1.1,
                 label=r"Integer limit $\log 2$")
    axis.set(xlabel=r"$\log\log N$", ylabel=r"$\kappa_2(N,N)$",
             xlim=(2.41, 2.96), ylim=(.61, 2.17))
    axis.yaxis.set_major_locator(MultipleLocator(.25))
    axis.grid(axis="y", alpha=.2)
    axis.legend(frameon=False, loc="upper right", fontsize=9)
    fig.savefig(HERE / "curvature-vs-loglog.png", dpi=160)
    plt.close(fig)

def main():
    data = count()
    primes = prime_list(max(TARGETS))
    old = {(r["N"], r["u"], r["world"]): r["coefficients"]
           for r in json.loads((PREVIOUS / "zeros.json").read_text())}
    rows, summary = [], []
    for n in TARGETS:
        degree = max(len(data[n, u, "integers"]) for u in US)-1
        full = data[n, Fraction(1), "integers"]
        assert sum(full) == n and full[0] == 1
        assert data[n, Fraction(1), "true"][0] == 0
        e_int = np.ones(1)
        e_ref = np.ones(1)
        previous = 0
        for u in US:
            z = cutoff(n, u)
            c, ints = data[n, u, "true"], data[n, u, "integers"]
            assert sum(ints) == n and sum(c) == int(primes.searchsorted(n-1))
            assert c == old[n, float(u), "true"]
            if (n, float(u), "integers") in old:
                assert ints == old[n, float(u), "integers"]
            stop = int(primes.searchsorted(z, side="right"))
            p = primes[previous:stop]
            active = p[n % p != 0]
            e_int = np.convolve(e_int, multiply_linear(1/(p-1), degree))[:degree+1]
            e_ref = np.convolve(e_ref, multiply_linear(1/(active-2), degree))[:degree+1]
            previous = stop
            observed, predicted = [], []
            for k in range(1, len(c)-1):
                obs, integer = curvature(c, k), curvature(ints, k)
                if obs is not None:
                    cross = c[k]**2 - c[k-1]*c[k+1]
                    assert (obs > 0) - (obs < 0) == (cross > 0) - (cross < 0)
                base = sd(n, k, primes)
                shift = integer - curvature(full, k) if integer is not None else None
                rmodel, imodel = curvature(e_ref, k), curvature(e_int, k)
                delta = rmodel - imodel if rmodel is not None and imodel is not None else None
                pred = (base + shift + delta
                        if obs is not None and delta is not None and shift is not None else None)
                analytic = sd(n, k, primes, True) if u == 1 and k >= 2 else None
                rows.append([n, float(u), z, k, *c[k-1:k+2], obs, integer, base,
                             shift, delta, pred, analytic])
                observed.append(obs)
                predicted.append(pred)
            summary.append([n, float(u), z, ",".join(map(str, c)), ",".join(map(str, ints)),
                            display(observed), display(predicted)])
    with (HERE / "curvature.csv").open("w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow("N u z k c_prev c c_next kappa integer_kappa SD_full integer_cutoff_change local_change control SD_local_full".split())
        writer.writerows(rows)
    plot_endpoint(rows)
    with (HERE / "grid.csv").open("w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow("N u z c integer_counts kappa_display control_display".split())
        writer.writerows(summary)


if __name__ == "__main__":
    main()
