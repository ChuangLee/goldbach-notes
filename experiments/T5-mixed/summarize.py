"""Aggregate only unit columns unless the output explicitly says otherwise."""
import csv
from math import fsum, gcd, isqrt, log
import tempfile

import numpy as np
from run import ROOT, TARGETS, cutoff, read_raw

# All exponents are written with denominator 20.
LEVELS = (4, 6, 8, 9, 10, 11, 12)
SIEVE_LEVELS = (6, 8, 10, 11, 12)


def write_csv(name, rows):
    with (ROOT / name).open("w", newline="", encoding="ascii") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: (f"{v:.12g}" if isinstance(v, (float, np.floating)) else v)
                             for k, v in row.items()})


def small_factors(n):
    primes = []
    p = 2
    while p * p <= n:
        while n % p == 0:
            primes.append(p)
            n //= p
        p = 3 if p == 2 else p + 2
    if n > 1:
        primes.append(n)
    return primes


def sieve_weights(n, r):
    # Squared normalized truncated divisor sum. The lcm transformation
    # collects its coefficients as a linear functional on the AP columns.
    lambdas = []
    for d in range(1, r + 1):
        primes = small_factors(d)
        if gcd(d, n) != 1 or len(primes) != len(set(primes)):
            continue
        mu = (-1)**len(primes)
        lambdas.append((d, mu * log(r / d) / log(r)))
    weights = np.zeros(r*r, dtype=np.float64)  # index q - 1
    for d, ld in lambdas:
        for e, le in lambdas:
            weights[d*e//gcd(d, e) - 1] += ld*le
    return weights



def rosser_weights(n, level, upper):
    """Standard Rosser weights at z=D^(1/3), with strict stopping tests."""
    largest = cutoff(level - 1, 1, 3)
    primes = [p for p in range(largest, 1, -1) if n % p and small_factors(p) == [p]]
    weights = {1: 1}

    def extend(d, start, depth):
        for i in range(start, len(primes)):
            p = primes[i]
            if ((depth + 1) % 2 == int(upper)) and d * p**3 >= level:
                continue
            product = d * p
            assert product <= level
            weights[product] = (-1)**(depth + 1)
            extend(product, i+1, depth+1)

    extend(1, 0, 0)
    return primes, weights


def rosser_row(n, t, level, upper, ordinary, phi, u, w, um, wm):
    primes, weight = rosser_weights(n, level, upper)
    indices = np.array(list(weight), dtype=np.int64) - 1
    coeff = np.array(list(weight.values()), dtype=np.int64)
    def signed(values):
        return fsum(coeff * values[indices])
    prime_mass = int(sum(coeff * ordinary["prime_count"][indices]))
    lambda_mass = signed(ordinary["lambda_mass"])
    prime_centered = signed(um)
    lambda_centered = signed(wm)
    return dict(N=n, theta=t/20, D=level, z=level**(1/3), side="upper" if upper else "lower",
                sieve_prime_count=len(primes), coefficient_l1=len(weight), largest_q=max(weight),
                main_factor=fsum(coeff / phi[indices]), prime_mass=prime_mass,
                prime_mix=int(sum(coeff * u[indices])), prime_centered=prime_centered,
                prime_abs_terms=fsum(abs(um[indices])),
                prime_centered_over_mass=prime_centered/prime_mass if prime_mass else "",
                lambda_mass=lambda_mass, lambda_mix=signed(w), lambda_centered=lambda_centered,
                lambda_abs_terms=fsum(abs(wm[indices])),
                lambda_centered_over_mass=lambda_centered/lambda_mass if lambda_mass else "")

def analyze_target(n, outputs):
    raw = read_raw(n)
    a = {key: np.array([row[key] for row in raw], dtype=(
        np.float64 if key in ("lambda_mix", "lambda_mass", "max_lambda_centered") else np.int64
    )) for key in raw[0] if key != "N"}
    q, phi = a["q"], a["phi"]
    pi = int(a["prime_count"][0])
    u = a["prime_sum"]
    w = a["lambda_mix"]
    um = u - u[0] / phi
    wm = w - w[0] / phi
    maxu = a["max_prime_centered_times_phi"] / phi
    maxw = a["max_lambda_centered"]
    unit = a["gcd_N"] == 1
    sqfree = a["squarefree"] == 1
    ratio = u * phi / pi
    cratio = um * phi / pi
    active = a["active_primes"]
    z = np.abs(um) / np.sqrt(np.maximum(active, 1))
    outputs["targets"].append(dict(
        N=n, Q=int(q[-1]), pi=pi, prime_mix=u[0], lambda_mass=a["lambda_mass"][0],
        lambda_mix=w[0], reduced=int(sum(unit)), reduced_squarefree=int(sum(unit & sqfree)),
        max_abs_unrestricted_prime_prefix=int(a["max_prime_centered_times_phi"][3]),
        max_abs_unrestricted_lambda_prefix=maxw[3]*phi[3]))
    lower = 0
    for t in LEVELS:
        theta = t / 20
        upper = cutoff(n, t, 20)
        mask = unit & (q <= upper)
        outputs["levels"].append(dict(
            N=n, theta=theta, Q=upper, n_moduli=int(sum(mask)),
            prime_endpoint_abs_over_pi=np.abs(um[mask]).sum() / pi,
            prime_prefix_abs_over_pi=maxu[mask].sum() / pi,
            lambda_endpoint_abs_over_N=np.abs(wm[mask]).sum() / n,
            lambda_prefix_abs_over_N=maxw[mask].sum() / n))
        in_band = mask & (q > lower)
        groups = [("all_reduced", in_band), ("reduced_squarefree", in_band & sqfree),
                  ("reduced_nonsquarefree", in_band & ~sqfree)]
        for label, m in groups:
            if not m.any():
                continue
            r = np.abs(ratio[m])
            cr = np.abs(cratio[m])
            outputs["bands"].append(dict(
                N=n, q_min=lower+1, q_max=upper, theta_upper=theta,
                group=label, n_moduli=int(sum(m)), median_terms=np.median(a["prime_count"][m]),
                median_active=np.median(active[m]), median_abs_prime_sum=np.median(np.abs(u[m])),
                median_abs_ratio=np.median(r), p95_abs_ratio=np.quantile(r, .95),
                p99_abs_ratio=np.quantile(r, .99), max_abs_ratio=r.max(),
                median_abs_centered_ratio=np.median(cr), p95_abs_centered_ratio=np.quantile(cr, .95),
                median_scaled_centered=np.median(z[m]), max_scaled_centered=z[m].max()))
        lower = upper
    eligible = np.where(unit & sqfree & (q > 1) & (active > 0))[0]
    for metric, score in (("relative_abs", np.abs(ratio)), ("centered_over_sqrt_active", z)):
        order = np.lexsort((q[eligible], -score[eligible]))
        for rank, i in enumerate(eligible[order[:8]], 1):
            outputs["outliers"].append(dict(
                N=n, metric=metric, rank=rank, q=q[i], factors="*".join(map(str, small_factors(int(q[i])))),
                phi=phi[i], prime_count=a["prime_count"][i], active_primes=active[i],
                prime_sum=u[i], signed_ratio=ratio[i], centered=um[i],
                centered_over_sqrt_active=z[i]))
    for t in SIEVE_LEVELS:
        upper = cutoff(n, t, 20)
        for upper_sieve in (True, False):
            outputs["rosser"].append(rosser_row(n, t, upper, upper_sieve, a, phi, u, w, um, wm))
        r = isqrt(upper)
        weights = sieve_weights(n, r)
        indices = np.flatnonzero(weights)
        coeff = weights[indices]
        def linear(series):
            return fsum(coeff * series[indices])
        response = linear(u)
        centered = linear(um)
        w_response = linear(w)
        w_centered = linear(wm)
        prime_mass = linear(a["prime_count"])
        lambda_mass = linear(a["lambda_mass"])
        outputs["sieve"].append(dict(
            N=n, theta=t/20, R=r, R_squared=r*r, coefficient_l1=fsum(abs(coeff)),
            main_factor=fsum(coeff / phi[indices]), prime_mass=prime_mass, prime_mix=response,
            prime_centered=centered, prime_abs_terms=fsum(abs(coeff * um[indices])),
            prime_mix_over_mass=response/prime_mass, prime_centered_over_mass=centered/prime_mass,
            lambda_mass=lambda_mass, lambda_mix=w_response, lambda_centered=w_centered,
            lambda_abs_terms=fsum(abs(coeff * wm[indices])),
            lambda_centered_over_mass=w_centered/lambda_mass))


def make_plot(levels, sieve):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    colors = ("#005b96", "#3b7c5a", "#b7471b", "#8457a6", "#bb8000", "#243d69")
    for n, color in zip(TARGETS, colors):
        left = [r for r in levels if r["N"] == n]
        right = [r for r in sieve if r["N"] == n]
        axs[0].plot([r["theta"] for r in left], [r["lambda_prefix_abs_over_N"] for r in left],
                    marker=".", color=color, label=f"{n:,}", linewidth=1.5)
        axs[1].plot([r["theta"] for r in right], [r["prime_centered_over_mass"] for r in right],
                    marker=".", color=color, linewidth=1.5)
    axs[0].set_ylabel(r"$N^{-1}\sum_{q\leq N^\theta,\,(q,N)=1}\max_y|\Delta_\Lambda(q,y)|$")
    axs[0].set_xlabel(r"modulus exponent $\theta$")
    axs[0].set_yscale("log")
    axs[0].legend(title="Even target", fontsize=8, title_fontsize=8, frameon=False, ncol=2)
    axs[1].axhline(0, color="0.5", linewidth=0.8)
    axs[1].set_ylabel(r"$T_R^{c}/M_R$")
    axs[1].set_xlabel(r"sieve exponent $\theta$ ($R^2\leq N^\theta$)")
    for ax in axs:
        ax.grid(axis="y", alpha=.28)
    fig.savefig(ROOT / "levels.png", dpi=165)
    plt.close(fig)


def summarize_all():
    outputs = {key: [] for key in ("targets", "levels", "bands", "outliers", "sieve", "rosser")}
    for n in TARGETS:
        analyze_target(n, outputs)
    for name, rows in outputs.items():
        write_csv(f"{name}.csv", rows)
    # Keep Matplotlib's font-cache writes separate from the project.
    import os
    with tempfile.TemporaryDirectory() as config:
        os.environ.setdefault("MPLCONFIGDIR", config)
        make_plot(outputs["levels"], outputs["sieve"])


if __name__ == "__main__":
    summarize_all()
