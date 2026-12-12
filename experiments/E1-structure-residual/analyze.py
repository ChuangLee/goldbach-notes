"""Recompute all tables from counts.u32. Index i in the file corresponds to N=2i."""
import csv
import json
from math import isqrt, log, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.interpolate import CubicSpline

C2 = 0.66016181584686957393
CHUNK = 500_000
COUNTS = np.memmap('counts.u32', dtype=np.uint32, mode='r')
X = 2 * (len(COUNTS) - 1)
WINDOWS = [x for x in (10**5, 10**6, 10**7, 10**8) if x <= X]
if X not in WINDOWS and X >= 12:
    WINDOWS.append(X)


def primes_through(limit):
    mask = np.ones(limit + 1, dtype=bool)
    mask[:2] = False
    for p in range(2, isqrt(limit) + 1):
        if mask[p]:
            mask[p*p::p] = False
    return np.flatnonzero(mask).tolist()


PRIMES = primes_through(max(97, isqrt(X//2)))
LAYERS = [p for p in PRIMES if p <= 97]
MODULI = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31]
# The last two classes are 'least odd prime >97' and 'power of two'.
FACTOR_LABELS = list(map(str, LAYERS[1:])) + ['>97', '2^a']


def write_csv(name, rows):
    with open(name, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def integral_spline():
    # Integrate 2 * int_2^(N/2); t=2*exp(u*log(N/4)), 0<=u<=1.
    grid = np.linspace(log(4), log(X), max(5, int(800 * log(X/4))))
    nodes, weights = np.polynomial.legendre.leggauss(64)
    span = (grid - log(4))[:, None]
    log_t = log(2) + (nodes + 1) * span / 2
    t_over_n = np.exp(log_t - grid[:, None])
    y = (span * t_over_n / (log_t * (grid[:, None] + np.log1p(-t_over_n)))) @ weights
    spline = CubicSpline(grid, y)
    sample = np.unique(np.r_[np.arange(6, min(202, X+1), 2),
                             2*np.rint(np.geomspace(3, X/2, 201)).astype(int), X])
    errors = []
    for n in sample:
        # Independent adaptive quadrature in the original t coordinate.
        ref = 2*quad(lambda t: 1/(log(t)*log(n-t)), 2, n/2,
                     epsabs=1e-13, epsrel=3e-13, limit=200)[0]
        errors.append(abs(n*spline(log(n))/ref - 1))
    return spline, {'samples': len(sample), 'nodes': len(grid), 'order': 64,
                    'max_rel': max(errors), 'worst_N': int(sample[np.argmax(errors)])}


def singular(n):
    lo = int(n[0])
    rem = n // (n & -n)  # odd part of N/2
    product = np.full(len(n), 2*C2)
    category = np.full(len(n), len(FACTOR_LABELS)-2, dtype=np.int16)
    category[rem == 1] = len(FACTOR_LABELS)-1
    for j, p in enumerate(PRIMES[1:]):
        if p > max(97, isqrt(int(n[-1]))):
            break
        multiples = slice(-lo % p, None, p)
        product[multiples] *= (p-1)/(p-2)
        if p <= 97:
            np.minimum(category[multiples], j, out=category[multiples])
        power = p
        while power <= n[-1]:
            rem[-lo % power::power] //= p
            power *= p
    idx = rem > 1
    q = rem[idx]
    product[idx] *= (q-1)/(q-2)
    return product, category


def factorization(n):
    factors = []
    for p in PRIMES:
        if p*p > n:
            break
        exponent = 0
        while n % p == 0:
            exponent += 1
            n //= p
        if exponent:
            factors.append(str(p) if exponent == 1 else f'{p}^{exponent}')
    if n > 1:
        factors.append(str(n))
    return ' × '.join(factors)


def group_add(array, labels, delta):
    for i, weights in enumerate((None, delta, delta**2)):
        array[i] += np.bincount(labels, weights=weights, minlength=array.shape[1])


scale = {x: dict(den=0., sums=np.zeros(len(LAYERS)+2), size=0,
                 groups={p: np.zeros((3, p)) for p in MODULI},
                 factors=np.zeros((3, len(FACTOR_LABELS)))) for x in WINDOWS}


def window_stats(x, N, r, I, d, delta, cats):
    s = scale[x]
    s['den'] += r @ r
    s['size'] += len(r)
    for p in MODULI:
        group_add(s['groups'][p], N % p, delta)
    group_add(s['factors'], cats, delta)
    model = I.copy()
    for j, p in enumerate([1] + LAYERS):
        if p == 2:
            model *= 2
        if p > 2:
            model *= 1 - 1/(p-1)**2
            model[(-int(N[0])//2) % p::p] *= (p-1)/(p-2)
        error = r - model
        s['sums'][j] += error @ error
    s['sums'][-1] += d @ d


def analyze():
    spline, quality = integral_spline()
    bins, extremes = [], []
    for k in range(1, X.bit_length()):
        first, last = 2**k, min(2**(k+1)-2, X)
        counts = COUNTS[first//2:last//2+1]
        arg = int(np.argmin(counts))
        base = dict(k=k, first=first, last=last, r_min=int(counts[arg]), first_at_r_min=first+2*arg)
        size = 0
        sums = np.zeros(4)
        dmin, dmax, hmin, hmax = np.inf, -np.inf, np.inf, -np.inf
        top = []
        for lo in range(max(3, first//2), last//2+1, CHUNK):
            hi = min(lo+CHUNK, last//2+1)
            n = np.arange(lo, hi, dtype=np.int64)
            N = 2*n
            r = COUNTS[lo:hi].astype(float)
            I = N * spline(np.log(N))
            factor, cats = singular(n)
            H = I * factor
            d = r - H
            delta = d / np.sqrt(H)
            ratio = r / H
            size += len(n)
            sums += [delta.sum(), delta @ delta, np.abs(d).sum(), d @ d]
            dmin, dmax = min(dmin, delta.min()), max(dmax, delta.max())
            hmin, hmax = min(hmin, H.min()), max(hmax, H.max())
            # Retain exact tie ordering by N at the cutoff.
            take = min(5, len(n))
            threshold = np.partition(ratio, take-1)[take-1]
            ids = np.flatnonzero(ratio <= threshold)
            ids = ids[np.lexsort((N[ids], ratio[ids]))[:take]]
            top = sorted(top + [(ratio[i], int(N[i]), int(r[i]), H[i]) for i in ids])[:5]
            for x in WINDOWS:
                a, b = max(0, (x+3)//4-lo), min(len(n), x//2-lo+1)
                if a < b:
                    sel = slice(a, b)
                    window_stats(x, N[sel], r[sel], I[sel], d[sel], delta[sel], cats[sel])
        row = dict(base, valid=size, mean=None, sd=None, delta_min=None, delta_max=None,
                   ratio_min=None, mae=None, rmse=None, z_low=None, z_high=None)
        if size:
            mean, m2, mae, mse = sums/size
            sd = sqrt(max(0, m2-mean**2))
            row.update(mean=mean, sd=sd, delta_min=dmin, delta_max=dmax,
                       ratio_min=top[0][0], mae=mae, rmse=sqrt(mse))
            if sd:
                row.update(z_low=(sqrt(hmin)+mean)/sd, z_high=(sqrt(hmax)+mean)/sd)
            for rank, (ratio, N, r, H) in enumerate(top, 1):
                extremes.append(dict(k=k, rank=rank, N=N, factors=factorization(N), r=r, HL=H, ratio=ratio))
        bins.append(row)
        print(f'k={k} last={last} valid={size}', flush=True)
    write_csv('dyadic.csv', bins)
    write_csv('worst.csv', extremes)
    return quality


def save_windows():
    curves, classes, effects = [], [], []
    for x, s in scale.items():
        assert s['size'] == x//2-(x+3)//4+1
        prev = None
        for w, value in zip([1] + LAYERS + ['inf'], s['sums']/s['den']):
            curves.append(dict(X=x, count=s['size'], w=w, E=value, rms_relative=sqrt(value),
                               reduction='' if prev is None else prev-value))
            prev = value
        for group, a in list(s['groups'].items()) + [('spf', s['factors'])]:
            cnt, total, squares = a
            assert cnt.sum() == s['size']
            mu = total.sum()/cnt.sum()
            ss = squares.sum() - mu**2 * cnt.sum()
            take = cnt > 0
            means = total[take]/cnt[take]
            frac = np.sum(cnt[take]*(means-mu)**2)/ss
            for i in np.flatnonzero(take):
                label = FACTOR_LABELS[i] if group == 'spf' else i
                mean = total[i]/cnt[i]
                classes.append(dict(X=x, group=group, label=label, count=int(cnt[i]), mean=mean,
                                    sd=sqrt(max(0, squares[i]/cnt[i]-mean**2))))
            effects.append(dict(X=x, group=group, mean_all=mu, sd_all=sqrt(ss/cnt.sum()), eta2=frac))
    write_csv('compression.csv', curves)
    write_csv('conditional.csv', classes)
    write_csv('effects.csv', effects)


if __name__ == '__main__':
    quality = analyze()
    save_windows()
    Path('quadrature.json').write_text(json.dumps(quality, indent=2)+'\n')
