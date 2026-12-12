"""Verify exact energy layers and exhibit rational distributions on actual levels."""
from fractions import Fraction
import json
from math import isqrt
from pathlib import Path

import numpy as np

from certificates import proper_divisor_sums


HERE = Path(__file__).resolve().parent
LIMIT = 10**6


def lower_layers(f):
    targets = np.arange(4, LIMIT+1, 2)
    split = np.searchsorted(targets, 64**2, side="right")
    small = []
    for n in targets[:split]:
        energy = f[2:n-1] + f[2:n-1][::-1]
        small.append(np.bincount(energy[energy <= 64], minlength=65)[1:])
    direct = np.array(small).T
    prime = f == 0
    prime[:2] = False
    least = np.full(len(targets), -1)
    total = 0
    with np.load(HERE.parent / "T14-exact/lower-tail.npz") as archive:
        old = archive["counts"]
        for k in range(1, 65):
            counts = np.zeros(len(targets), dtype=np.int64)
            counts[:split] = direct[k-1]
            for n in np.flatnonzero(f[2:k*k+1] == k) + 2:
                counts[split:] += 2 * prime[targets[split:] - n]
            assert np.array_equal(old[k-1], counts)
            least[(least < 0) & (counts > 0)] = k
            total += int(counts.sum())
    with np.load(HERE.parent / "T14-exact/targets.npz") as archive:
        assert np.array_equal(least, archive["least_positive"])
    assert targets[least < 0].tolist() == [4]
    prefix_f = np.cumsum(f[2:])
    first = 2*prefix_f[targets-4]
    d_fail = targets[(least > 0) & (first < (targets-3)*least)].tolist()
    floor_fails = [[], []]
    for n in range(4, 32, 2):
        _, totals = moments(f, n, False)
        lower = [isqrt(min(a, n-a)-1)+1 for a in range(2, n-1)]
        for i in (1, 2):
            if totals[i] < sum(t**i for t in lower):
                floor_fails[i-1].append(n)
    assert floor_fails == [[4, 6], [4, 6]] and d_fail == [6, 8, 10]
    return dict(targets=len(targets), layers=64, positive_ordered=total,
                median=int(np.median(least[least > 0])), maximum=int(least.max()),
                maximizing_N=targets[least == least.max()].tolist(),
                failures_d_bound_through_million=d_fail, failures_L1_L2_below_32=floor_fails)


def sigma3(n):
    return sum(d**3 + (0 if d*d == n else (n//d)**3)
               for d in range(1, isqrt(n)+1) if n % d == 0)


def moments(f, n, odd):
    a = np.arange(3, n-1, 2) if odd else np.arange(2, n-1)
    s = f[a] + a + 1
    u = f[a] + f[n-a]
    mass, first, second = len(a), int(u.sum()), sum(int(v)**2 for v in u)
    c = n+2
    cross = (sigma3(n//2) - (sigma3(n//4) if n % 4 == 0 else 0)) if odd else (
        5*sigma3(n) - (6*n-1)*(int(f[n])+n+1)) // 12
    cross -= 2*(int(f[n-1])+n)
    assert sum(int(x)*int(y) for x, y in zip(s, s[::-1])) == cross
    assert first == 2*int(s.sum()) - c*mass
    assert second == 2*sum(int(v)**2 for v in s) + 2*cross - 4*c*int(s.sum()) + c*c*mass
    return u, (mass, first, second)


def three_levels(f, n, odd):
    u, _ = moments(f, n, odd)
    even = u[u % 2 == 0]
    mass, first, second = len(even), int(even.sum()), sum(int(v)**2 for v in even)
    levels, ends = [], []
    for factor in ((101, 3, 15) if odd else (11, 6, 12)):
        for p in range((n-2)//factor, 2, -1):
            a = factor*p
            lev = int(f[a] + f[n-a])
            if f[p] == 0 and factor % p and lev % 2 == 0:
                levels.append(lev)
                ends.append(a)
                break
    weights = []
    for i, v in enumerate(levels):
        j, k = levels[(i+1) % 3], levels[(i+2) % 3]
        weights.append(Fraction(second-(j+k)*first+j*k*mass, (v-j)*(v-k)))
    assert min(weights) > 0 and min(levels) > 0
    assert [sum(w*v**r for w, v in zip(weights, levels)) for r in range(3)] == [mass, first, second]
    return dict(N=n, odd_window=odd, composite_ends=ends, even_levels=levels,
                weights=list(map(str, weights)), odd_entries_unchanged=len(u)-mass)


def coupling(x, n):
    a = [i for i in range(3,n-1,2) if 2*i != n]
    vals = sorted(x[i] for i in a)
    z = vals.count(0)
    q = sum(t*t for t in vals)
    real = sum(x[i]*x[n-i] for i in a)
    low = sum(v*w for v,w in zip(vals,reversed(vals)))
    paired = vals[2*z:]
    high = 2*sum(v*w for v,w in zip(paired[::2], paired[1::2]))
    theta = Fraction(real-low, high-low)
    threshold = sum(v*v for v in vals[z:2*z])
    assert 0 <= theta <= 1 and theta*high + (1-theta)*low == real
    return dict(N=n, z=z, D=q-real, T_z=threshold, upper_cost=q-high, upper_weight=str(theta))


if __name__ == "__main__":
    f = np.array(proper_divisor_sums(LIMIT), dtype=np.int64)
    checked = [4, 6, 98, 1000, 20000, LIMIT]
    for n in checked:
        for odd in (False, True):
            moments(f, n, odd)
    n = 20000
    h = [0]*(n+1)
    for d in range(2, n//2+1):
        for e in range(2, n//d+1):
            h[d*e] += d*(d*d-1)*(e*e-1)
    result = dict(ordered_moments_checked=checked, lower_layers=lower_layers(f),
                  triangles=[three_levels(f, LIMIT, odd) for odd in (False, True)],
                  couplings=dict(f=coupling(f[:n+1].tolist(), n), h=coupling(h, n)))
    (HERE / "energy.json").write_text(json.dumps(result, indent=2) + "\n")
