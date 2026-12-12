"""E1 ordered prime counts, lowest r/HL per mille, ordinary integer energy."""
import csv
import gzip
import hashlib
import itertools
import json
from collections import Counter
from math import comb, isqrt, log, prod
from pathlib import Path

import numpy as np
from scipy.fft import irfft, next_fast_len, rfft
from scipy.integrate import quad
from scipy.interpolate import CubicSpline

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "E1-structure-residual" / "counts.u32"
SHA256 = "c29d4b0992e494b314e33c81c7e475a931cc3c083f210be0de4dad87b3ead21c"
C2 = 0.66016181584686957393
# Both endpoints included. Index i in counts.u32 is N/2.
WINDOWS = {"all": (3, 50_000_000), "upper_half": (25_000_000, 50_000_000)}
MODULI = (3, 4, 5, 7, 8, 9, 11, 13, 16, 17, 19, 23, 25, 30, 105)
SEEDS = (260608, 260609, 260610)


def hl_integral():
    grid = np.linspace(log(4), log(100_000_000), int(800 * log(100_000_000 / 4)))
    nodes, weights = np.polynomial.legendre.leggauss(64)
    span = (grid - log(4))[:, None]
    log_t = log(2) + (nodes + 1) * span / 2
    fraction = np.exp(log_t - grid[:, None])
    values = (span * fraction / (log_t * (grid[:, None] + np.log1p(-fraction)))) @ weights
    return CubicSpline(grid, values)


def prime_list(limit):
    sieve = np.ones(limit + 1, dtype=bool)
    sieve[:2] = False
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            sieve[p*p::p] = False
    return np.flatnonzero(sieve)


def factors(indices, primes):
    lo, hi = int(indices[0]), int(indices[-1])
    remaining = indices // (indices & -indices)
    product = np.full(len(indices), 2 * C2)
    for p0 in primes:
        p = int(p0)
        if p == 2:
            continue
        if p * p > hi:
            break
        product[-lo % p::p] *= (p - 1) / (p - 2)
        power = p
        while power <= hi:
            remaining[-lo % power::power] //= p
            power *= p
    idx = remaining > 1
    product[idx] *= (remaining[idx] - 1) / (remaining[idx] - 2)
    return product


def lowest(indices, ratios, size):
    if len(ratios) > size:
        threshold = np.partition(ratios, size - 1)[size - 1]
        eligible = np.flatnonzero(ratios <= threshold)
        order = np.lexsort((indices[eligible], ratios[eligible]))[:size]
        eligible = eligible[order]
        return indices[eligible], ratios[eligible]
    return indices, ratios


def select(counts):
    spline = hl_integral()
    primes = prime_list(isqrt(len(counts) - 1))
    candidates = {name: (np.empty(0, dtype=np.int64), np.empty(0)) for name in WINDOWS}
    for lo in range(3, len(counts), 400_000):
        stop = min(lo + 400_000, len(counts))
        idx = np.arange(lo, stop)
        n = idx * 2
        ratio = counts[lo:stop] / (n * spline(np.log(n)) * factors(idx, primes))
        for name, (first, last) in WINDOWS.items():
            left, right = max(first, lo) - lo, min(last + 1, stop) - lo
            if left >= right:
                continue
            retained = (last - first + 1) // 1000 + 1
            new = lowest(idx[left:right], ratio[left:right], retained)
            old = candidates[name]
            candidates[name] = lowest(np.r_[old[0], new[0]], np.r_[old[1], new[1]], retained)
    return candidates


def energy(indices):
    """Integer pair-sum counts from a zero-padded real convolution, in blocks for checks."""
    offsets = np.asarray(indices, dtype=np.int64) - min(indices)
    width = int(max(offsets)) + 1
    length = next_fast_len(2 * width - 1, real=True)
    mask = np.zeros(length)
    mask[offsets] = 1
    spectrum = rfft(mask, overwrite_x=True)
    del mask
    spectrum *= spectrum
    sums = irfft(spectrum, n=length, overwrite_x=True)
    del spectrum
    total_pairs = value = 0
    max_error = 0.
    for lo in range(0, length, 500_000):
        chunk = sums[lo:lo+500_000]
        integers = np.rint(chunk)
        max_error = max(max_error, float(np.max(np.abs(chunk - integers))))
        coeff = integers.astype(np.int64)
        assert coeff.min() >= 0 and coeff.max() <= len(indices)
        total_pairs += int(coeff.sum())
        value += int(coeff @ coeff)
    assert total_pairs == len(indices)**2 and max_error < 1e-4
    return value, max_error


def uniform_mean(length, size):
    """Expected ordered energy of a uniform size-m subset, without replacement."""
    triples = 4 * (comb(length//2, 2) + comb((length+1)//2, 2))
    four = (2 * length**3 + length)//3 - (2 * length**2 - length) - triples
    def prob(d):
        return prod((size-j)/(length-j) for j in range(d))
    return 2 * size**2 - size + triples * prob(3) + four * prob(4)


def bins(first, last):
    """Split each dyad of N/2 in 32 equal slices (singletons near zero)."""
    for k in range(first.bit_length()-1, last.bit_length()):
        base = 1 << k
        step = max(1, base//32)
        for start in range(base, 2*base, step):
            lo, stop = max(start, first), min(start+step, last+1)
            if lo < stop:
                yield lo, stop


def strata(selected, first, last):
    result = []
    for lo, stop in bins(first, last):
        a, b = selected.searchsorted([lo, stop])
        if b > a:
            result.append((lo, stop, selected[a:b]))
    return result


def control(groups, modulus, seed):
    rng = np.random.default_rng(seed)
    draws = []
    for lo, stop, values in groups:
        counts = np.bincount(values % modulus, minlength=modulus)
        for residue in np.flatnonzero(counts):
            first = lo + (int(residue) - lo) % modulus
            length = (stop - first + modulus - 1)//modulus
            draws.append(first + modulus * rng.choice(length, size=counts[residue], replace=False))
    return np.concatenate(draws)


def residues(name, selected, groups):
    for q in MODULI:
        observed = np.bincount((2*selected) % q, minlength=q)
        expected = np.zeros(q)
        for lo, stop, values in groups:
            # First get the exact counts of i modulo q, then map i to N=2i.
            ns = (stop - lo)//q + ((np.arange(q) - lo) % q < (stop-lo) % q)
            np.add.at(expected, (2*np.arange(q)) % q, ns * (len(values)/(stop-lo)))
        assert abs(sum(expected) - len(selected)) < 1e-6
        for a in range(q):
            yield dict(window=name, q=q, residue_N=a, observed=int(observed[a]),
                       expected_location=float(expected[a]))


def save(name, rows):
    with (HERE/name).open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def verify(counts, idx, ratio):
    # Independent factorization of N and adaptive quadrature for distributed ranks.
    order = np.lexsort((idx, ratio))
    errors = []
    ranks = np.r_[np.linspace(0, len(idx)-2, 21, dtype=int), len(idx)-1]
    for rank in np.unique(ranks):
        j = order[rank]
        n = int(idx[j]) * 2
        rem = n
        while rem % 2 == 0:
            rem //= 2
        factors_odd = []
        p = 3
        while p * p <= rem:
            if rem % p == 0:
                factors_odd.append(p)
                while rem % p == 0:
                    rem //= p
            p += 2
        if rem > 1:
            factors_odd.append(rem)
        integral = 2*quad(lambda t: 1/(log(t)*log(n-t)), 2, n/2,
                          epsrel=4e-13, limit=200)[0]
        hl = 2*C2*integral*prod((p-1)/(p-2) for p in factors_odd)
        errors.append(abs(ratio[j]*hl/counts[idx[j]] - 1))
    assert max(errors) < 1e-9
    return max(errors)


def run():
    with SOURCE.open("rb") as src:
        assert hashlib.file_digest(src, "sha256").hexdigest() == SHA256
    counts = np.memmap(SOURCE, dtype="<u4", mode="r")
    assert len(counts) == WINDOWS["all"][1]+1
    # Compare the FFT and finite-population expectation with direct small enumerations.
    test = []
    for subset in itertools.combinations(range(9), 4):
        pairs = Counter(a+b for a in subset for b in subset)
        expected = sum(x*x for x in pairs.values())
        assert energy(subset)[0] == expected
        test.append(expected)
    assert abs(np.mean(test) - uniform_mean(9, 4)) < 1e-12
    candidates = select(counts)
    energy_rows, residue_rows, summary = [], [], {}
    with gzip.open(HERE/"selected.csv.gz", "wt", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["window", "rank", "N", "r_ordered", "ratio_r_HL"])
        for name, (idx, ratio) in candidates.items():
            first, last = WINDOWS[name]
            size = (last - first + 1)//1000
            assert len(np.unique(idx)) == size + 1
            order = np.lexsort((idx, ratio))
            next_index = int(idx[order[size]])
            next_ratio = float(ratio[order[size]])
            error = verify(counts, idx, ratio)
            idx, ratio = idx[order[:size]], ratio[order[:size]]
            for j in range(size):
                rank = j + 1
                writer.writerow([name, rank, int(2*idx[j]), int(counts[idx[j]]), format(ratio[j], ".17g")])
            selected = np.sort(idx)
            groups = strata(selected, first, last)
            residue_rows.extend(residues(name, selected, groups))
            true_energy, err = energy(selected)
            def record(mode, seed, val, err):
                energy_rows.append(dict(window=name, model=mode, seed=seed, m=size, E2=val,
                                        E2_over_m3=val/size**3, max_roundoff=err))
            record("observed", "", true_energy, err)
            record("uniform_expectation", "", uniform_mean(last-first+1, size), "")
            for modulus in (1, 105):
                for seed in SEEDS:
                    sample = control(groups, modulus, seed)
                    val, err = energy(sample)
                    record(f"location_mod_{modulus}", seed, val, err)
            summary[name] = dict(even_candidates=last-first+1, m=size, min_ratio=float(ratio.min()),
                                 cutoff_ratio=float(ratio[-1]), next_N=2*next_index, next_ratio=next_ratio,
                                 cutoff_gap=next_ratio-float(ratio[-1]), min_N=int(2*selected[0]),
                                 median_N=float(2*np.median(selected)), max_N=int(2*selected[-1]),
                                 zero_count=int(np.sum(counts[idx] == 0)), max_HL_check_error=error)
            print(name, summary[name], flush=True)
    save("energy.csv", energy_rows)
    save("residues.csv", residue_rows)
    (HERE/"summary.json").write_text(json.dumps(summary, indent=2)+"\n")


if __name__ == "__main__":
    run()
