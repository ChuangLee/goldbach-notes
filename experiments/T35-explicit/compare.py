"""One process, conductor transforms streamed, float32 inputs mapped read-only.

The largest window and its prefix sums each use 16 MB. Budget 350 MB RSS
including the mapped inputs, transforms, conductor table and interpreter.
Run through tools/run-limited.sh from the project root.
"""
import argparse
from dataclasses import dataclass
import math
from pathlib import Path
import re

import numpy as np

from constants import (Layer, conductor_factors, conductor_sums, moment,
                       prime_factors, universal_derivatives)

L21 = Path(__file__).resolve().parents[1] / "L21-lambda"


@dataclass
class Sample:
    source: str
    k: int
    layer: str
    fixed: dict
    lo: int
    hi: int
    old: float
    obs: float | None
    se: float | None = None


def read_samples():
    samples = []
    for line in (L21 / 'an2.out').read_text().splitlines():
        m = re.search(r'k=\s*(\d+) (\S+)\s+\[(\d+),(\d+)\).*?cov=\s*([+\-.\d]+)\(([.\d]+)\) pred=\s*([+\-.\d]+)', line)
        if m:
            k, layer, lo, hi, obs, se, old = m.groups()
            k = int(k)
            fixed = {} if layer == 'all' else {prime_factors(k)[0]: int(layer == 'p|N')}
            samples.append(Sample('an2', k, layer, fixed, int(lo), int(hi), float(old), float(obs), float(se)))
    composites = {6, 10, 12, 14, 15, 21}
    for line in (L21 / 'an1.out').read_text().splitlines():
        m = re.match(r'^\[(\d+),(\d+)\) L=', line)
        if m:
            lo, hi = map(int, m.groups())
        m = re.search(r'k=\s*(\d+) cov=\s*([+\-.\d]+)\(([.\d]+)\)', line)
        if m and int(m[1]) in composites:
            samples.append(Sample('an1', int(m[1]), 'all', {}, lo, hi, 0., float(m[2]), float(m[3])))
    labels = {'3|N': {3: 1}, '3!|N': {3: 0}, '4|N': {}, 'N=2 mod 4': {},
              '15|N': {3: 1, 5: 1}, '(N,105)=1': {3: 0, 5: 0, 7: 0}, '210|N': {3: 1, 5: 1, 7: 1}}
    samples.append(Sample('var', 1, 'all', {}, 4_000_000, 8_000_000, 111.40, None))
    for line in (L21 / 'an2.out').read_text().splitlines():
        m = re.match(r'^\s*(.+?)\s+var=([.\d]+)\s+pred=([.\d]+)$', line)
        if m:
            layer, obs, old = m.groups()
            samples.append(Sample('var', 1, layer, labels[layer], 4_000_000, 8_000_000, float(old), float(obs)))
    return samples


def select_layer(n, sample):
    keep = np.ones(len(n), dtype=bool)
    for p, required in sample.fixed.items():
        keep &= (n % p == 0) == bool(required)
    if sample.layer in ('4|N', 'N=2 mod 4'):
        keep &= n % 4 == (0 if sample.layer == '4|N' else 2)
    return keep


def observations(y, sample):
    count = 0
    sums = np.zeros(3)
    for left in range(sample.lo + sample.lo % 2, sample.hi, 200_000):
        n = np.arange(left, min(left+200_000, sample.hi), 2)
        n = n[select_layer(n, sample)]
        a, b = y[n//2].astype(float), y[sample.k*n//2].astype(float)
        count += len(n)
        sums += (a.sum(), b.sum(), np.dot(a, b))
    mean_a, mean_b, raw = sums/count
    centered = raw-mean_a*mean_b
    rounded_error = .00501 if sample.k == 1 else .000501
    if sample.obs is not None and abs(centered-sample.obs) > rounded_error:
        raise ArithmeticError(f'observation mismatch: {sample}, found {centered}')
    return centered, raw-centered


def integer_diagonal(singular, sample, fac, counts, vals):
    """Actual integer-window mean; Möbius inversion of (N,d)=1 and N >= d²."""
    m0, m1 = (sample.lo+1)//2, (sample.hi+1)//2
    weights = np.empty(m1-m0)
    n_selected = 0
    for left in range(m0, m1, 100000):
        m = np.arange(left, min(left+100000, m1))
        keep = select_layer(2*m, sample)
        n_selected += np.count_nonzero(keep)
        weights[left-m0:left-m0+len(m)] = keep*np.sqrt(
            singular[m].astype(float)*singular[sample.k*m].astype(float))
    limit = math.isqrt(sample.hi-1)
    allowed = np.array([fac[d] is not None and math.gcd(d, sample.k) == 1
                        for d in range(limit+1)])
    coprime_sums = np.zeros(limit+1)
    for b in np.flatnonzero(allowed):
        conductors = np.arange(b, limit+1, b)
        conductors = conductors[allowed[conductors]]
        first = (m0+b-1)//b
        prefix = np.empty(len(weights[first*b-m0::b])+1)
        prefix[0] = 0.
        np.cumsum(weights[first*b-m0::b], out=prefix[1:])
        start = (conductors**2 + 2*b-1)//(2*b) - first
        start = np.clip(start, 0, len(prefix)-1)
        coprime_sums[conductors] += (-1)**len(fac[b])*(prefix[-1]-prefix[start])
    d = np.flatnonzero(allowed)
    return 4/math.sqrt(sample.k)*np.dot(vals[d]/counts[d]**2, coprime_sums[d])/n_selected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--conductors', type=int, default=32000)
    parser.add_argument('--primes', type=int, default=4000000)
    args = parser.parse_args()
    samples = read_samples()
    ks = sorted({s.k for s in samples})
    cutoffs = [args.conductors//4, args.conductors//2, args.conductors]
    fac = conductor_factors(cutoffs[-1])
    vals, counts = conductor_sums(ks, fac)
    universal = universal_derivatives(args.primes)
    y = np.load(L21 / 'data/y.npy', mmap_mode='r')
    singular = np.load(L21 / 'data/S.npy', mmap_mode='r')
    print(f'# D={cutoffs}, P={args.primes}, free odd-prime derivatives={universal[0]:.10f},{universal[1]:.10f}')
    print('# asym = averaged log polynomial + C(D); finite_CRT = continuous window / CRT weights; finite_N = actual N and S.npy; Q=sqrt(N)')
    print('# delta = observed centered y minus asym; meanprod = raw minus centered y')
    print('source\tk\tlayer\tlo\thi\told\tobs\tse\tC(D/4)\tC(D/2)\tC(D)\tasym\tfinite_CRT\tfinite_N\tdelta\tasym/old\tobs/old\tmeanprod')
    for s in samples:
        layer = Layer(s.k, s.fixed, fac, universal)
        column = vals[:, ks.index(s.k)]
        constants, asym, finite = moment(s.k, layer, column, counts, s.lo, s.hi, cutoffs)
        finite_n = integer_diagonal(singular, s, fac, counts, column)
        observed, meanprod = observations(y, s)
        ratio = (asym/s.old, observed/s.old) if s.old else (None, None)
        values = (s.old, observed, s.se, *constants, asym, finite, finite_n, observed-asym, *ratio, meanprod)
        print('\t'.join([s.source, str(s.k), s.layer, str(s.lo), str(s.hi)] +
                        ['NA' if v is None else f'{v:.6f}' for v in values]))


if __name__ == '__main__':
    main()
