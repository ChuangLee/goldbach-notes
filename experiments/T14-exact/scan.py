#!/usr/bin/env python3
"""Exact ordered energy statistics, inclusive even targets. Python 3 + NumPy."""
import argparse
import csv
from math import isqrt
from pathlib import Path

import numpy as np

MOD = 998244353
ROOT = 3
CUTOFF = 64


def transform(data, inverse=False):
    n = len(data)
    assert (MOD - 1) % n == 0
    rev = np.array([0], dtype=np.int32)
    while len(rev) < n:
        rev = np.concatenate((2 * rev, 2 * rev + 1))
    out = data[rev].copy()
    width = 2
    while width <= n:
        step = pow(ROOT, (MOD - 1) // width, MOD)
        if inverse:
            step = pow(step, -1, MOD)
        powers = np.ones(1, dtype=np.int64)
        while len(powers) < width // 2:
            powers = np.concatenate((powers, powers * step % MOD))
            step = step * step % MOD
        blocks = out.reshape(-1, width)
        half = width // 2
        left = blocks[:, :half].copy()
        right = blocks[:, half:] * powers % MOD
        blocks[:, :half] = (left + right) % MOD
        blocks[:, half:] = (left - right) % MOD
        width *= 2
    if inverse:
        out = out * pow(n, -1, MOD) % MOD
    return out


def ordered_zeroes(isprime, targets):
    # q^i encodes the odd prime 2i+1, so a target 2m uses coefficient m-1.
    odd = isprime[1::2]
    size = 1 << (2 * len(odd) - 2).bit_length()
    seq = np.zeros(size, dtype=np.int64)
    seq[:len(odd)] = odd
    freq = transform(seq)
    counts = transform(freq * freq % MOD, inverse=True)[targets // 2 - 1]
    counts[targets == 4] = 1
    return counts


def divisors(limit):
    n = np.arange(limit + 1, dtype=np.int64)
    sigma = n.copy()
    sigma3 = n ** 3
    for d in range(1, limit // 2 + 1):
        sigma[2*d::d] += d
        sigma3[2*d::d] += d ** 3
    return sigma, sigma3


def positive_levels(energy, isprime, targets, cutoff):
    limit = int(targets[-1])
    comp = np.flatnonzero((np.arange(limit+1) >= 2) & ~isprime)
    comp = comp[np.argsort(energy[comp], kind='stable')]
    small = comp[energy[comp] <= cutoff]
    assert len(small) ** 2 + 2 * len(small) < 65535
    tail = np.zeros((cutoff, len(targets)), dtype=np.uint16)
    primes = np.flatnonzero(isprime)
    for i, a in enumerate(small):
        level = energy[a]
        partners = primes[1:] if a % 2 else primes[:1]
        partners = partners[:np.searchsorted(partners, limit-a, side='right')]
        tail[level-1, (a+partners)//2-2] += 2
        both = small[i:]
        mask = ((both + a) % 2 == 0) & (both + a <= limit) & (energy[both] + level <= cutoff)
        b = both[mask]
        tail[energy[b]+level-1, (a+b)//2-2] += np.where(b == a, 1, 2).astype(np.uint16)
    # For unresolved targets, any positive pair has a composite endpoint a.
    seen = tail.any(axis=0)
    second = np.where(seen, (tail != 0).argmax(axis=0) + 1, -1)
    for i in np.flatnonzero(~seen):
        n = int(targets[i])
        best = None
        for a in comp:
            level = int(energy[a])
            if best is not None and level >= best:
                break
            if a <= n-2:
                best = min(best, level + int(energy[n-a])) if best is not None else level + int(energy[n-a])
        if best is not None:
            second[i] = best
    return tail, second


def exact_moments(n, sigma, sigma3, odd):
    index = np.arange(len(sigma))
    s = np.where((index >= 2) & ((index % 2 == 1) | (not odd)), sigma, 0)
    mass = n // 2 - 2 if odd else n - 3
    c = n+2
    total = np.cumsum(s)[n-2]
    squares = np.cumsum(s*s)[n-2]
    if odd:
        cross = sigma3[n//2] - np.where(n%4 == 0, sigma3[n//4], 0)
    else:
        numerator = 5*sigma3[n] - (6*n-1)*sigma[n]
        assert np.all(numerator % 12 == 0)
        cross = numerator // 12
    cross -= 2*sigma[n-1]
    first = 2*total - c*mass
    second = 2*squares + 2*cross - 4*c*total + c*c*mass
    # If all energies are positive, u_n(a) >= ceil(sqrt(min(a,n-a))).
    roots = np.fromiter((isqrt(int(a)-1)+1 if a >= 2 else 0 for a in index), np.int64)
    if odd:
        roots[::2] = 0
    half = n//2
    bound = 2*roots.cumsum()[half-1] + roots[half]
    bound2 = 2*(roots**2).cumsum()[half-1] + roots[half]**2
    return mass, first, second, bound, bound2


def triangle(n, energy, prevprime, moments, factors, odd):
    mass, first, second = moments[:3]
    levels = []
    valid = np.ones(len(n), dtype=bool)
    for m in factors:
        p = prevprime[(n-2)//m]
        a = m*p
        valid &= (p >= 3) & (m % np.maximum(p, 1) != 0)
        if odd:
            valid &= (a % 2 == 1)
        levels.append(energy[a] + energy[n-a])
    low, middle, high = levels
    valid &= (low > 0) & (low < middle) & (middle < high) & (low*mass < first) & (first < middle*mass)
    # Python integers for the secants even if intermediate products are large.
    l, t, h = [x.astype(object) for x in levels]
    left = np.asarray(second - (l+t)*first + l*t*mass, dtype=np.int64)
    right = np.asarray((l+h)*first - l*h*mass - second, dtype=np.int64)
    return valid, left, right


def odd_energy_counts(n, limit):
    flags = np.zeros(limit+1, dtype=np.int64)
    s = np.arange(1, isqrt(limit)+1)**2
    flags[s] = 1
    flags[2*s[2*s <= limit]] = 1
    flags[1] = 0
    marked = np.flatnonzero(flags)
    both = np.zeros_like(flags)
    for a in marked:
        b = marked[:np.searchsorted(marked, limit-a, side='right')]
        both[a+b] += 1
    return 2*(flags.cumsum()[n-2] - both[n])


def save_csv(path, columns):
    with path.open('w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(columns)
        w.writerows(zip(*columns.values()))


def calculate(limit, dest):
    if not (4 <= limit <= 10**6 and limit % 2 == 0):
        raise ValueError('limit must be even and between 4 and 1000000')
    dest.mkdir(parents=True, exist_ok=True)
    n = np.arange(4, limit+1, 2, dtype=np.int64)
    sigma, sigma3 = divisors(limit)
    # C <= Q by Cauchy. These exact bounds cover all int64 moment intermediates.
    max_int = np.iinfo(np.int64).max
    sum_sigma = sum(map(int, sigma))
    sum_squares = sum(int(s)*int(s) for s in sigma)
    assert 4*sum_squares + (limit+2)**2*limit < max_int
    assert 4*(limit+2)*sum_sigma < max_int and 5*int(sigma3.max()) < max_int
    energy = sigma - np.arange(limit+1) - 1
    isprime = energy == 0
    isprime[:2] = False
    prevprime = np.maximum.accumulate(np.where(isprime, np.arange(limit+1), 0))
    ordered = ordered_zeroes(isprime, n)
    diagonal = isprime[n//2].astype(np.int64)
    assert np.all(ordered%2 == diagonal)
    g = (ordered+diagonal)//2
    tail, positive = positive_levels(energy, isprime, n, CUTOFF)
    # With multiplicity: when zero occurs once, the second is the least positive.
    # All targets in this finite run are checked for zero before this convention is used.
    assert np.all(ordered > 0)
    data = dict(N=n, R=ordered, g=g, least_positive=positive,
                second_ordered=np.where(ordered>=2, 0, positive),
                second_unordered=np.where(g>=2, 0, positive),
                odd_energy=odd_energy_counts(n, limit))
    for name, odd, factors in [('all', False, (11, 6, 12)), ('odd', True, (101, 3, 15))]:
        moments = exact_moments(n, sigma, sigma3, odd)
        mass, first, second, bound, bound2 = moments
        valid, left, right = triangle(n, energy, prevprime, moments, factors, odd)
        data.update({name+'_M1':first, name+'_M2':second, name+'_gap1':first-bound,
                     name+'_gap2':second-bound2, name+'_triangle_domain':valid.astype(np.uint8),
                     name+'_triangle_lower':left, name+'_triangle_upper':right})
    # 0 on a one-point spectrum would be ambiguous; -1 is the missing-value marker.
    data['all_floor1'] = np.where(positive>=0, data['all_M1']-(n-3)*positive, -1)
    data['all_floor2'] = np.where(positive>=0, data['all_M2']-positive*data['all_M1'], -1)
    np.savez_compressed(dest/'targets.npz', **data)
    np.savez_compressed(dest/'lower-tail.npz', counts=tail)
    # Exact per-level totals, including zero and all positive energies up to 64.
    save_csv(dest/'levels.csv', dict(level=np.arange(CUTOFF+1),
             ordered_count=[int(ordered.sum()), *tail.sum(axis=1, dtype=np.int64)],
             targets_present=[int((ordered>0).sum()), *(tail>0).sum(axis=1)],
             max_count=[int(ordered.max()), *tail.max(axis=1)]))
    mods, residues, frequencies, witnesses = [], [], [], []
    for m in range(2, 65):
        rem = g % m
        freq = np.bincount(rem, minlength=m)
        first_at = np.full(m, limit+2, dtype=np.int64)
        np.minimum.at(first_at, rem, n)
        for k in range(m):
            mods.append(m)
            residues.append(k)
            frequencies.append(freq[k])
            witnesses.append(first_at[k] if freq[k] else -1)
    save_csv(dest/'residues.csv', dict(modulus=mods, residue=residues, targets=frequencies, first_N=witnesses))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--limit', type=int, default=10**6)
    parser.add_argument('--out', type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    calculate(args.limit, args.out)
