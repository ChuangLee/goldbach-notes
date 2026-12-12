"""Exhaustive pre-specified family. Run with python3 run.py (NumPy, SciPy, cc).

X is fixed at 10^7 by default. Each of the 160 features has two two-sided
Pearson tests with all n included. One Holm family covers all 320 p-values.
The upper half and the subset excluding primes are descriptive sensitivity checks.
"""
import argparse
import csv
import ctypes
import itertools
import json
import math
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from scipy.stats import random_table

HERE = Path(__file__).resolve().parent
PRIMES = (3, 5, 7, 11, 13, 17, 19)
DRAWS = 99_999
SEED = 20261208
BLOCK = 200_000
TARGETS = {"lambda": np.array([-1, 1, -1, 1, -1]),
           "mu": np.array([0, 0, -1, 1, -1])}
SIGNS = np.array([-1, 0, 1])


def sieve(limit):
    # At this limit 0 <= n' <= n log_2(n)/2 fits in signed int32.
    if not 4 <= limit <= 10_000_000:
        raise ValueError("supported interval is 4 through 10,000,000")
    arrays = [np.zeros(limit + 1, dtype=t)
              for t in (np.int8, np.int8, np.int32, np.uint8)]
    with tempfile.TemporaryDirectory() as tmp:
        libpath = Path(tmp) / "sieve.so"
        subprocess.run(["cc", "-O3", "-std=c99", "-shared", "-fPIC",
                        str(HERE / "sieve.c"), "-o", str(libpath)], check=True)
        func = ctypes.CDLL(str(libpath)).t8_sieve
        func.argtypes = [ctypes.c_int] + [
            np.ctypeslib.ndpointer(a.dtype, 1, flags="C_CONTIGUOUS") for a in arrays]
        if func(limit, *arrays):
            raise MemoryError("least-prime sieve")
    return arrays


def lookup_tables():
    chars, fermat, delta = {}, {}, {}
    for p in PRIMES:
        chi = -np.ones(p, dtype=np.int8)
        chi[0] = 0
        chi[[a * a % p for a in range(1, p)]] = 1
        chars[p] = chi
        fermat[p] = np.array([
            chi[((pow(a, p - 1, p * p) - 1) // p) % p] if a % p else 0
            for a in range(p * p)], dtype=np.int8)
        for order in (1, 2, 3):
            modulus = p ** (order + 1)
            v = np.arange(modulus, dtype=np.int64)
            # Each integer division by p consumes one p-adic digit.
            for _ in range(order):
                powers = np.fromiter((pow(int(a), p, modulus) for a in v),
                                     dtype=np.int64, count=v.size)
                v = ((v - powers) % modulus) // p
                modulus //= p
            delta[p, order] = chi[v]
    return chars, fermat, delta


def features(n, deriv, norms, tables):
    chars, fermat, delta = tables
    for name, lut in (("fermat", fermat), ("jacobi", chars)):
        base = {p: lut[p][n % len(lut[p])] for p in PRIMES}
        for degree in (1, 2, 3):
            for factors in itertools.combinations(PRIMES, degree):
                f = base[factors[0]]
                for p in factors[1:]:
                    f = f * base[p]
                yield name, "*".join(map(str, factors)), f
    for (p, order), lut in delta.items():
        yield "delta", f"p{p}-order{order}", lut[n % len(lut)]
    yield "derivative", "equals-one", (deriv == 1).astype(np.int8)
    yield "derivative", "coprime-to-n", (np.gcd(n, deriv) == 1).astype(np.int8)
    yield "derivative", "parity", 1 - 2 * (deriv % 2).astype(np.int8)
    for p, chi in chars.items():
        yield "derivative", f"legendre-{p}", chi[deriv % p]
    for bit, field in enumerate(("gaussian", "sqrt-minus-two", "eisenstein")):
        represented = ((norms >> bit) & 1).astype(np.int8)
        yield "norm", field, 2 * represented - 1


def collect(limit, arrays, tables):
    lam, mu, deriv, norms = arrays
    counts = {}
    for half, (start, end) in enumerate(((1, limit // 2), (limit // 2 + 1, limit))):
        for first in range(start, end + 1, BLOCK):
            stop = min(first + BLOCK, end + 1)
            idx = slice(first, stop)
            n = np.arange(first, stop, dtype=np.int32)
            group = (lam[idx] > 0).astype(np.int8) + 2 * (mu[idx] != 0)
            group = group.astype(np.int8)
            group[deriv[idx] == 1] = 4
            for family, feature, f in features(n, deriv[idx], norms[idx], tables):
                key = family, feature
                if key not in counts:
                    counts[key] = np.zeros((2, 3, 5), dtype=np.int64)
                counts[key][half] += np.bincount((f + 1) * 5 + group,
                                                minlength=15).reshape(3, 5)
    return counts


def score(table, labels):
    n = int(table.sum())
    row, col = table.sum(axis=1), table.sum(axis=0)
    sx, sy = int(row @ SIGNS), int(col @ labels)
    centered = int(SIGNS @ table @ labels) * n - sx * sy
    xx = n * int(row @ (SIGNS ** 2)) - sx ** 2
    yy = n * int(col @ (labels ** 2)) - sy ** 2
    return centered / math.sqrt(xx * yy) if xx and yy else float("nan")


def permutation_test(table, labels, rng, draws):
    # Collapse the five diagnostic strata to the two/three distinct Y values.
    cols = np.unique(labels)
    obs = np.column_stack([table[:, labels == y].sum(axis=1) for y in cols])
    nonempty = obs.sum(axis=1) > 0
    signs, obs = SIGNS[nonempty], obs[nonempty]
    nonempty = obs.sum(axis=0) > 0
    cols, obs = cols[nonempty], obs[:, nonempty]
    if len(signs) < 2 or len(cols) < 2:
        return 1., 0.
    row, col = obs.sum(axis=1), obs.sum(axis=0)
    n = int(row.sum())
    shift = int(row @ signs) * int(col @ cols)
    weights = signs[:, None] * cols
    threshold = abs(n * int(np.sum(obs * weights)) - shift)
    hits = 0
    for start in range(0, draws, 20_000):
        tables = random_table.rvs(row, col, size=min(draws - start, 20_000),
                                  method="patefield", random_state=rng)
        raw = np.sum(tables * weights, axis=(1, 2))
        hits += np.count_nonzero(abs(n * raw - shift) >= threshold)
    # Separate analytic upper bound. Each +/- row is a sample without
    # replacement from labels in [-1,1]. Allocate the deviation in proportion
    # to sqrt(row size), then apply Hoeffding and the two-sided union bound.
    active = row[signs != 0]
    denom = 2 * sum(math.sqrt(int(size)) for size in active) ** 2
    log_upper = math.log(2 * len(active)) - (threshold / n) ** 2 / denom
    return (hits + 1) / (draws + 1), min(0., log_upper / math.log(10))


def evaluate(counts, draws):
    records = []
    rng = np.random.default_rng(SEED)
    for (family, feature), two_halves in counts.items():
        full = two_halves.sum(axis=0)
        for target, labels in TARGETS.items():
            p, log_bound = permutation_test(full, labels, rng, draws)
            records.append(dict(family=family, feature=feature, target=target,
                                r=score(full, labels), p_mc=p, p_holm=None,
                                log10_p_bound_bonf=log_bound,
                                r_upper_half=score(two_halves[1], labels),
                                r_without_primes=score(full[:, :4], labels[:4])))
    number = len(records)
    floor = 0.
    for i, record in enumerate(sorted(records, key=lambda a: a["p_mc"])):
        floor = max(floor, min(1., (number - i) * record["p_mc"]))
        record["p_holm"] = floor
        record["log10_p_bound_bonf"] = min(0., math.log10(number) +
                                           record["log10_p_bound_bonf"])
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=10_000_000)
    parser.add_argument("--draws", type=int, default=DRAWS)
    parser.add_argument("--output", type=Path, default=HERE)
    args = parser.parse_args()
    if args.draws < 1:
        parser.error("--draws must be positive")
    arrays = sieve(args.limit)
    counts = collect(args.limit, arrays, lookup_tables())
    records = evaluate(counts, args.draws)
    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / "tests.csv").open("w") as f:
        writer = csv.DictWriter(f, fieldnames=records[0])
        writer.writeheader()
        writer.writerows(records)
    data = {"limit": args.limit, "draws": args.draws, "seed": SEED,
            "counts": {f"{fam}/{label}": v.tolist()
                       for (fam, label), v in counts.items()}}
    (args.output / "tables.json").write_text(json.dumps(data, separators=(",", ":")) + "\n")
    assert len(records) == 320 and all(v.sum() == args.limit for v in counts.values())
    print(f"{len(records)} tests, {sum(r['p_holm'] <= .05 for r in records)} Holm rejections")


if __name__ == "__main__":
    main()
