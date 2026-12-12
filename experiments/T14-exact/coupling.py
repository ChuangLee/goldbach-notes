#!/usr/bin/env python3
"""Exact excess above the cost of pairing every zero endpoint to a positive one."""
import argparse
from heapq import heappop, heappush
from pathlib import Path

import numpy as np

from scan import divisors


def coupling_cost(energy, targets, second_moment, odd):
    nrows = len(targets)
    observed = np.empty(nrows, dtype=np.int64)
    required = np.full(nrows, -1, dtype=np.int64)
    maxsq = np.zeros(nrows, dtype=np.int64)
    smaller, larger = [], []  # z smallest positive energies, other positives
    z = count = sum_squares = chosen_squares = largest = 0
    for i, n0 in enumerate(targets):
        n = int(n0)
        for a in range(max(2, n-3), n-1):
            if odd and a % 2 == 0:
                continue
            e = int(energy[a])
            count += 1
            if e:
                sum_squares += e*e
                largest = max(largest, e)
                heappush(larger, e)
            else:
                z += 1
        while len(smaller) < z and larger:
            e = heappop(larger)
            heappush(smaller, -e)
            chosen_squares += e*e
        while smaller and larger and -smaller[0] > larger[0]:
            u, v = -heappop(smaller), heappop(larger)
            heappush(smaller, -v)
            heappush(larger, u)
            chosen_squares += v*v-u*u
        # True D is unchanged by deleting a fixed point of the reflection.
        observed[i] = 2*sum_squares - int(second_moment[i])//2
        maxsq[i] = largest*largest
        cost = chosen_squares
        if odd and n//2 % 2:
            e = int(energy[n//2])
            z_after = z - (e == 0)
            if 2*z_after > count-1:
                continue
            if e == 0 and len(smaller) > z_after:
                cost -= smaller[0]**2
            elif e and smaller and e <= -smaller[0]:
                cost += larger[0]**2-e*e
        elif 2*z > count:
            continue
        required[i] = cost
    return observed, required, maxsq


def run(dest):
    with np.load(dest/'targets.npz') as data:
        targets = data['N']
        limit = int(targets[-1])
        sigma, _ = divisors(limit)
        energy = sigma - np.arange(limit+1) - 1
        result = dict(N=targets)
        for sector in ('all', 'odd'):
            d, t, maxsq = coupling_cost(energy, targets, data[sector+'_M2'], sector=='odd')
            result[sector+'_D'] = d
            result[sector+'_T'] = t
            if sector=='odd':
                result['odd_maxsq_bound'] = maxsq
    np.savez_compressed(dest/'coupling.npz', **result)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=Path(__file__).resolve().parent)
    run(parser.parse_args().out)
