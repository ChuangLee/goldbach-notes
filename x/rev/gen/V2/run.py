#!/usr/bin/env python3
"""V2 reproduction. N=65536: the 32N real FFT holds <100 MiB of arrays
including work space. Cuts use at most 180 by pi(N) doubles (<10 MiB).
Peak estimate including SciPy/HiGHS <550 MiB. One process, one BLAS thread.
Run through the project's tools/run-limited.sh -m 2. `verify` reads only.
"""
import os
import sys
from pathlib import Path

sys.dont_write_bytecode = True
for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                 "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"

import argparse
import json
import math
from functools import lru_cache

import numpy as np
from scipy.fft import irfft, next_fast_len, rfft
from scipy.optimize import linprog


ROOT = Path(__file__).resolve().parent
SIZES = (4096, 16384, 65536)


def product(*parts):
    dest = ROOT.joinpath(*parts)
    if not dest.is_absolute() or dest.resolve() != dest or ROOT not in dest.parents:
        raise ValueError(f"output path {dest}")
    if not dest.parent.is_dir():
        raise ValueError(f"missing product directory {dest.parent}")
    return dest


def primes(n):
    sieve = np.ones(n + 1, bool)
    sieve[:3] = False
    sieve[4::2] = False
    for v in range(3, math.isqrt(n) + 1, 2):
        if sieve[v]:
            sieve[v * v::2 * v] = False
    return np.flatnonzero(sieve).astype(np.int32)


def support(n, p, k, seed, run_length=1, extend=True, cycle=False):
    """Rotations of (+^r,0,-^r,0). At each seam the phase steps 0,-1,-2."""
    rng = np.random.default_rng(seed)
    middle = (n - k + 1) // 2
    t = np.abs(p - middle)
    d = 2 * run_length + 2
    steps = d // 2
    offset = int(rng.integers(k))
    cell = (t + offset) // k
    word, pos = np.divmod(cell, d)
    group, step = np.divmod(word, steps)
    anchors = rng.integers(d, size=int(group.max()) + 2)
    if cycle:
        anchors[:] = anchors[0]
    distance = (anchors[group] - anchors[group + 1]) % d
    phase = anchors[group] - np.minimum(2 * step, distance)
    typ = (pos + phase) % d
    chosen = (2 * t > k) & (((p < middle) & (typ < run_length)) |
                             ((p > middle) & (typ > run_length) & (typ < d - 1)))
    if extend:
        # A prime may also fill a guard cell when its entire reflected window is empty.
        used = np.zeros(n + 1, bool)
        used[p[chosen]] = True
        low = n - 2 * k + 2
        for i in rng.permutation(np.flatnonzero(~chosen)):
            v = int(p[i])
            if not (low <= 2 * v <= n) and not used[max(0, low-v):n-v+1].any():
                chosen[i] = used[v] = True
    return chosen


def smooth_world(n, p, k, run_length, anchors):
    """Analytic family. anchors are base-d digits; enumeration gives a seed-free search.
    Raw guard width 3k, box average over k consecutive integer translates.
    The output is f on p; all positive entries form the support.
    """
    d = 2*run_length + 2
    middle = (n - k + 1) // 2
    t = np.abs(p - middle)
    raw_t = np.arange(int(t.max())+k)
    word, pos = np.divmod(raw_t // (3*k), d)
    group, step = np.divmod(word, d//2)
    u = np.asarray(anchors)
    if len(u) < int(group.max())+2 or np.any((u < 0) | (u >= d)):
        raise ValueError("one base-d digit at each superblock boundary")
    phase = u[group] - np.minimum(2*step, (u[group]-u[group+1]) % d)
    typ = (pos+phase) % d
    result = np.zeros(len(p))
    for side, mask in ((p < middle, typ < run_length),
                       (p > middle, (typ > run_length) & (typ < d-1))):
        prefix = np.r_[0, np.cumsum(mask)]
        ok = side & (2*t > k)
        result[ok] = (d/run_length) * (prefix[t[ok]+k]-prefix[t[ok]])/k
    return result


def balanced_weights(chosen, cap):
    capacity = np.r_[0., np.cumsum(cap * chosen)]
    debt = np.arange(len(capacity)) - capacity
    left = np.minimum.accumulate(debt)
    right = np.maximum.accumulate(debt[::-1])[::-1]
    return np.diff(capacity + (left + right) / 2)


def linear_units(n):
    return math.sqrt(n) * math.log(n) / (8 * math.pi)


def intervals(p, w, unit):
    prefix = np.r_[0., np.cumsum(w - 1)]
    i, j = int(prefix.argmin()), int(prefix.argmax())
    lo, hi = sorted((i, j))
    return (prefix[j] - prefix[i]) / unit, (lo, hi, 1 if i <= j else -1)


def progressions(n, p, w, unit, qmax=None):
    """All (including non-reduced) residues, with exact omission by cardinality."""
    qmax = qmax or math.floor(math.sqrt(n) * math.log(n))
    delta = w - 1
    peak = 0.
    arg = (1, 0, 1)
    weight_bound = float(np.abs(delta).max())
    for q in range(1, qmax + 1):
        if ((n - 1) // q + 1) * weight_bound <= peak:
            break
        dev = np.bincount(p % q, weights=delta, minlength=q)
        a = int(np.abs(dev).argmax())
        if abs(dev[a]) > peak:
            peak = abs(float(dev[a]))
            arg = (q, a, 1 if dev[a] >= 0 else -1)
    return peak / unit, arg


def prefix_error(n, p, w):
    mass = np.zeros(n + 1)
    mass[p] = w * np.log(p.astype(float))
    return mass.cumsum() - np.arange(n + 1)


def variance(r):
    """All contained integer windows, including y=0 and h=N, via autocorrelation."""
    n = len(r) - 1
    # Subtracting a constant preserves increments and improves conditioning.
    z = r - np.mean(r)
    size = next_fast_len(2 * n + 1, real=True)
    zf = rfft(z, size)
    corr = irfft(zf.real ** 2 + zf.imag ** 2, size)[:n + 1]
    sq = np.r_[0., np.cumsum(z * z)]
    h = np.arange(1, n + 1)
    sums = sq[n+1] - sq[h] + sq[n+1-h] - 2 * corr[h]
    return np.maximum(sums, 0.) / (h * n * math.log(n) ** 2)


def variance_tangent(n, p, r, h):
    dh = r[h:] - r[:-h]
    total = np.r_[0., np.cumsum(dh)]
    lo, hi = np.maximum(0, p-h), np.minimum(p, n-h+1)
    denominator = h * n * math.log(n) ** 2
    grad = 2 * np.log(p.astype(float)) * (total[hi] - total[lo]) / denominator
    return float(dh @ dh / denominator), grad


@lru_cache(maxsize=None)
def arith(q):
    phi, mu, rem = q, 1, q
    for d in range(2, math.isqrt(q) + 1):
        if rem % d:
            continue
        phi -= phi // d
        rem //= d
        mu *= -1
        if rem % d == 0:
            mu = 0
        while rem % d == 0:
            rem //= d
    if rem > 1:
        phi -= phi // rem
        mu *= -1
    return mu / phi


def fourier(n, p, w, floor=.18, oversample=32):
    """Continuum enclosure, including all reduced a/q and all real beta.

    Both classical main terms are checked: integral from 0 to N and sum 1..N.
    A centered polynomial on a grid cell differs from its linear interpolant by
    <= pi^2 (M+N|mu/phi|)/(8 oversample^2), also valid for the integral.
    The denominator is bounded from below over the entire cell.
    """
    size = oversample * n
    weighted = w * np.log(p.astype(float))
    mass = float(weighted.sum())
    tape = np.zeros(size)
    tape[p] = weighted
    spec = rfft(tape).conj()
    spec *= np.exp((-1j * np.pi / oversample) * (np.arange(len(spec)) % (2 * oversample)))
    unit = math.sqrt(n) * math.log(n) ** 2
    qmax = max(1, math.ceil(((mass+n) / (floor * unit)) ** 2))
    low, high = 0., floor
    witness = None
    for q in range(1, qmax + 1):
        coeff = arith(q)
        total = mass + n * abs(coeff)
        reach = (total / (max(low, floor) * unit)) ** 2 / q - 1
        if reach < 0:
            continue
        # Conjugation covers negative centers. |beta| outside reach/N is trivial.
        centers = [a for a in range(q // 2 + 1) if math.gcd(a, q) == 1]
        for a in centers:
            center = a / q
            start = math.floor(size * center - oversample * reach)
            stop = math.ceil(size * center + oversample * reach) + 1
            grid = np.arange(start, max(start + 2, stop), dtype=np.int64)
            pos = grid % size
            half = np.minimum(pos, size-pos)
            val = np.where(pos <= size//2, spec[half], spec[half].conj())
            beta = (grid - center * size) / size
            arc = n * np.sinc(n * beta)
            phase = np.exp(-1j * np.pi * ((n*a) % (2*q)) / q)
            # The discrete formula uses its continuous extension at integer beta.
            b0 = beta - np.rint(beta)
            arc_d = n * np.sinc(n*b0) / np.sinc(b0) * np.exp(1j*np.pi*b0)
            for kind, main in (("integral", arc), ("sum", arc_d)):
                error = np.abs(val - coeff * phase * main)
                scaled = error / (unit * np.sqrt(q * (1 + n * np.abs(beta))))
                i = int(scaled.argmax())
                if scaled[i] > low:
                    low = float(scaled[i])
                    witness = (a, q, float(beta[i]), kind)
                near = np.minimum(np.abs(beta[:-1]), np.abs(beta[1:]))
                near[beta[:-1] * beta[1:] <= 0] = 0
                upper = (np.maximum(error[:-1], error[1:]) +
                         math.pi ** 2 * total / (8 * oversample ** 2))
                high = max(high, float(np.max(upper / (unit * np.sqrt(q * (1 + n*near))))))
    return low, high + 1e-8, witness


def cut_weights(n, p, chosen, w, cap, h0, goal=.965):
    """Kelley outer approximation of the variance epigraph on one support.

    The LP also separates every interval and progression. A box around the
    starting weights is widened only if necessary. The final Fourier check is
    independent of this fit.
    """
    unit = linear_units(n)
    ix = np.flatnonzero(chosen)
    start = w[ix].copy()
    rows, rhs = [], []
    best = None
    seen = set()
    for iteration in range(48):
        r = prefix_error(n, p, w)
        v = variance(r)
        h = int(np.argmax(v[h0-1:])) + h0
        ap, (q, a, sign_a) = progressions(n, p, w, unit)
        interval, (lo, hi, sign_i) = intervals(p, w, unit)
        value = max(ap, interval, v[h-1])
        if best is None or value < best[0]:
            best = (value, w.copy())
        # Include the quadratic supporting plane even when the initial point works.
        qv, g = variance_tangent(n, p, r, h)
        proposals = [(("v", iteration), qv, g[ix])]
        if ap > goal:
            proposals.append((("a", q, a, sign_a), ap, sign_a * (p[ix] % q == a) / unit))
        if interval > goal:
            proposals.append((("i", lo, hi, sign_i), interval,
                              sign_i * ((lo <= ix) & (ix < hi)) / unit))
        for key, actual, grad in proposals:
            if key not in seen:
                rows.append(np.r_[grad, -1.])
                rhs.append(float(grad @ w[ix] - actual))
                seen.add(key)
        if value <= goal and iteration:
            break
        radius = min(cap, .25 + .22 * iteration)
        bounds = list(zip(np.maximum(0., start-radius), np.minimum(cap, start+radius)))
        # Maximizing proximity to the start in tie cases is supplied by the box.
        result = linprog(np.r_[np.zeros(len(ix)), 1.], A_ub=np.asarray(rows), b_ub=rhs,
                         bounds=bounds+[(0., None)], method="highs")
        if not result.success:
            raise RuntimeError(result.message)
        w = np.zeros(len(p))
        w[ix] = result.x[:-1]
    return best[1]


def edge_count(n, p, k):
    """Integer count of ordered pairs in the WHOLE window, loops included."""
    left = np.searchsorted(p, n-2*k+2-p, side="left")
    right = np.searchsorted(p, n-p, side="right")
    return int(np.sum(right-left))


def hmin(v):
    bad = np.flatnonzero(v > 1.)
    return int(bad[-1] + 2) if len(bad) else 1


def lower_bound(n, k, h0):
    """One forced empty window in each reflected pair; includes long-scale lifts."""
    best = 0.
    for s in range(1, min(k, (n+1)//2)+1):
        if s >= h0:
            best = max(best, ((n-2*s+2)//2) * s / (n*math.log(n)**2))
        elif h0 + s <= n:
            pairs = max(0, min((n-2*s+1)//2, n-h0-2*s+1))
            best = max(best, pairs * s*s / (2*n*math.log(n)**2 *
                                            (math.sqrt(h0+s)+math.sqrt(h0))**2))
    return best


def pick(n, p, k, cap, targets):
    """Rank constructors cheaply, then separate cuts on the selected supports."""
    unit = linear_units(n)
    ranked = {h: [] for h in targets}
    for cycle in (False, True):
        for seed in range(24):
            chosen = support(n, p, k, seed, cycle=cycle)
            w = balanced_weights(chosen, cap)
            v = variance(prefix_error(n, p, w))
            line = max(progressions(n, p, w, unit, 32)[0], intervals(p, w, unit)[0])
            for h in targets:
                ranked[h].append((max(line, float(v[h-1:].max())), seed, cycle))
    fits = []
    for h in targets:
        choices = sorted(ranked[h])
        best = None
        for _, seed, cycle in choices[:3]:
            chosen = support(n, p, k, seed, cycle=cycle)
            w = cut_weights(n, p, chosen, balanced_weights(chosen, cap), cap, h)
            v = variance(prefix_error(n, p, w))
            line = max(progressions(n, p, w, unit)[0], intervals(p, w, unit)[0])
            score = max(line, float(v[h-1:].max()))
            if best is None or score < best[0]:
                best = (score, seed, cycle, w)
            if score <= .985:
                break
        fits.append((h, *best[1:]))
    return fits


def grid(n):
    ell = math.log(n)
    ks = sorted({math.floor(ell**a) for a in (1.25, 1.5, 1.75, 2.)} |
                {round(v*ell**2) for v in (.64, .82, 1.3, 1.7, 2.4)})
    for k in ks:
        yield k, 4., ([1] if k < .82*ell**2 else [1, math.ceil(8*ell**2)])
    yield math.floor(ell**1.5), 3., [1]


def metrics(n, p, w):
    unit = linear_units(n)
    iv, ia = intervals(p, w, unit)
    ap, aa = progressions(n, p, w, unit)
    fv, fu, fa = fourier(n, p, w)
    return ((float(ap), float(iv), fv, fu),
            {"AP": list(aa), "I_indices": list(ia), "F": list(fa)},
            variance(prefix_error(n, p, w)))


def surface_rows(n, k, cap, hfit, filename, data, arg, v):
    ap, iv, f_lo, f_hi = data
    D = {"N0": n, "k": k, "B": cap, "fit_H0": hfit, "grade": "n",
         "world": str(filename)}
    for fam, low, high in (("AP", 0., ap), ("I", 0., iv), ("F", 0., f_hi)):
        attr = ({"witness_residual": [f_lo, f_hi], "arg": arg["F"]} if fam == "F"
                else {"witness_residual": high, "arg": arg["AP" if fam == "AP" else "I_indices"]})
        yield dict(D, family=fam, tau_star=[low, high], **attr)
    nh = hmin(v)
    for h in sorted({1, hfit, min(n, nh), *(min(n, h) for h in (128, 512, 2048, n//2, n))}):
        ih = int(np.argmax(v[h-1:]))+h
        val = float(v[ih-1])
        floor = lower_bound(n, k, h)
        for fam, upper in (("V", val), ("AP+I+V+F", max(val, ap, iv, f_hi))):
            yield dict(D, family=fam, H0=h, tau_star=[floor, upper],
                       witness_residual=upper, max_variance_h=ih, variance_Hmin=nh)


def encode(row):
    return json.dumps(row, ensure_ascii=False, allow_nan=False, separators=(",", ":"))


def build():
    rows = []
    for n in SIZES:
        p = primes(n)
        for k, cap, targets in grid(n):
            for hfit, seed, cycle, w in pick(n, p, k, cap, targets):
                positive = w > 0
                assert edge_count(n, p[positive], k) == 0 and w.min() >= 0 and w.max() <= cap
                filename = product("worlds", f"n{n}-k{k}-b{cap:g}-h{hfit}.npz")
                data, arg, v = metrics(n, p, w)
                np.savez_compressed(filename, N0=n, k=k, B=cap, fit_H0=hfit, seed=seed,
                                    cycle=cycle, p=p[positive], f=w[positive], J_units=v)
                rows.extend(surface_rows(n, k, cap, hfit, filename, data, arg, v))
                print(n, k, cap, hfit, *(round(x, 3) for x in data),
                      round(float(v.max()), 3), hmin(v), flush=True)
    dest = product("surface.jsonl")
    dest.write_text("".join(encode(row)+"\n" for row in rows))


def verify():
    rows = [json.loads(s) for s in product("surface.jsonl").read_text().splitlines()]
    groups = {}
    for row in rows:
        groups.setdefault(row["world"], []).append(row)
    expected = {(n, k, cap, hfit) for n in SIZES for k, cap, hs in grid(n) for hfit in hs}
    found = set()
    for name, old in groups.items():
        file = product("worlds", Path(name).name)
        if str(file) != name:
            raise ValueError(name)
        with np.load(file, allow_pickle=False) as z:
            n, k, cap, hfit = int(z["N0"]), int(z["k"]), float(z["B"]), int(z["fit_H0"])
            p, u, f = primes(n), z["p"], z["f"]
            assert np.all(u[1:] > u[:-1]) and np.all(np.isin(u, p))
            assert np.all((0 < f) & (f <= cap)) and edge_count(n, u, k) == 0
            w = np.zeros(len(p))
            w[np.searchsorted(p, u)] = f
            S = support(n, p, k, int(z["seed"]), cycle=bool(z["cycle"]))
            assert np.all(S[w > 0])
            data, arg, v = metrics(n, p, w)
            assert np.allclose(v, z["J_units"], rtol=2e-10, atol=2e-10)
            r = prefix_error(n, p, w)
            for h in {1, k, n//2, n, int(v.argmax())+1, int(v[hfit-1:].argmax())+hfit}:
                direct = np.sum((r[h:]-r[:-h])**2)/(h*n*math.log(n)**2)
                assert abs(direct-v[h-1]) < 2e-8
            a, q, beta, kind = arg["F"]
            alpha = a/q + beta
            main = (n*np.sinc(n*beta)*np.exp(1j*np.pi*n*beta) if kind == "integral"
                    else np.exp(2j*np.pi*beta*np.arange(1, n+1)).sum())
            actual = abs(np.dot(w*np.log(p.astype(float)), np.exp(2j*np.pi*alpha*p.astype(float)))
                         - arith(q)*main)
            unit = math.sqrt(q*n*(1+abs(beta)*n))*math.log(n)**2
            assert abs(actual/unit - data[2]) < 3e-8
        new = list(surface_rows(n, k, cap, hfit, file, data, arg, v))
        assert len(new) == len(old)
        for x, y in zip(new, old):
            assert x.keys() == y.keys()
            for key in x:
                if key in ("tau_star", "witness_residual"):
                    assert np.allclose(x[key], y[key], rtol=2e-9, atol=2e-9)
                else:
                    assert x[key] == y[key]
            assert x["tau_star"][0] <= x["tau_star"][1] + 1e-8
        found.add((n, k, cap, hfit))
    assert found == expected
    print(encode({"grade":"n", "worlds":len(groups), "rows":len(rows), "edges":0}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", nargs="?", choices=("build", "verify"), default="build")
    opts = parser.parse_args()
    (verify if opts.command == "verify" else build)()
