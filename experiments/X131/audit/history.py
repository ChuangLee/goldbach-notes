"""Exact primal, dual and fixed-table witnesses for the two X131 clock models.

Run at repo root with python3 -B experiments/X131/audit/history.py
All assertions use fractions. An action orbit of size D is stored by multiplicity.
"""
import json
from fractions import Fraction as F
from itertools import product


def total(values):
    return sum(values, F(0))


def check_statuses(d):
    """0 means identity, 1 means nonidentity. Given 1, use a uniform nonzero shift."""
    b = d + 1
    words = list(product((0, 1), repeat=b))
    forced = {z: F(int(0 in z), 2**b - 1) for z in words}
    free = {z: forced[z] + F((-1)**z.count(0), 2**b) for z in words}
    assert min(free.values()) > 0 and min(forced.values()) == 0
    assert total(forced.values()) == total(free.values()) == 1
    for i in range(b):
        for z in words:
            alt = z[:i] + (1 - z[i],) + z[i + 1:]
            assert free[z] + free[alt] == forced[z] + forced[alt]
    return dict(order=d, all_nonzero_mass=[str(forced[words[-1]]), str(free[words[-1]])],
                equal_projections_omitting_any_one_guard=b)


def check_block(R, d=1):
    # C = 1. a_i * log(2) equals capacity / log2(D_i).
    guards = [2**(16 + i) for i in range(d + 1)]
    mu = total(F(1, g) for g in guards)
    s = 1 - mu
    D = {1: 2**(17 + d)}
    D.update({i: 2**(3 * (17 + d) + i - 2) for i in range(2, R + 1)})
    K, C = {1: R}, {1: F(1)}
    for i in range(2, R + 1):
        u = R - i + 1
        K[i] = 2 * u * (u + 1)
        old = total(F(1, D[j]) for j in range(2, i))
        C[i] = 2 * (s - old - F(u + 1, D[i])) / (s - F(K[i], D[i]))
        assert F(3, 2) < C[i] < F(5, 2)
    scales = [F(3, g.bit_length() - 1) for g in guards]
    scales += [C[i] / (D[i].bit_length() - 1) for i in D]
    assert all(x > y for x, y in zip(scales, scales[1:]))
    # Each guard has 1/D mass on identity and splits remaining mass uniformly.
    for g in guards:
        assert (1 - F(1, g)) / (g - 1) == F(1, g)
    H = total(F(1, j) for j in range(1, R + 1))
    p = {j: F(1, R - j + 1) / H for j in range(1, R + 1)}
    assert total(p.values()) == 1
    leak = 3 * mu + total(C[i] / D[i] for i in range(2, R + 1))
    upper = (1 / H + R * leak) / s
    rounds, tied, separate = [], [], []
    for t in range(1, R + 1):
        u = R - t + 1
        later = range(2, t + 1)
        now = range(1, t + 1)
        # Tied group. Pay p0 to each unserved group from the first row.
        # On later rows, give p0 extra to identity and the rest uniformly.
        p0 = F(1, u)
        base = total((C[i] - p0) / D[i] for i in later)
        assert all(C[i] >= p0 for i in later) and u * p0 == 1
        first = {j: p0 if j >= t else F(0) for j in range(1, R + 1)}
        guarantees = [first[j] + total((C[i] - p0) / D[i] + p0 * (j == i - 1)
                                       for i in later) for j in first]
        lower_tied = (3 - p0) * mu + min(min(guarantees), base + p0)
        # Dual. t-1 served groups each have mass 1/D_(j+1).
        b = (s - total(F(1, D[i]) for i in later)) / u
        groups = [F(1, D[j + 1]) if j < t else b for j in range(1, R + 1)]
        assert total(groups) == s and min(groups) > 0
        first_max = max(*groups, mu / (D[1] - R))
        upper_tied = 3 * mu + first_max
        for i in later:
            z = groups[i - 2]
            assert z == (1 - z) / (D[i] - 1)
            upper_tied += C[i] * z
        # Separate shifts. Pay uniformly on K_i permitted primary shifts.
        P = total(C[i] / K[i] for i in now)
        assert P <= 3
        ordinary = total(C[i] / K[i] for i in now) + total((3 - P) / g for g in guards)
        protected = min(total((3 - P) / g + P * (g == active) for g in guards)
                        for active in guards)
        lower_separate = min(ordinary, protected)
        upper_separate = 3 * mu + total(
            C[i] * max(s / K[i], mu / (D[i] - K[i])) for i in now)
        assert lower_tied == upper_tied == lower_separate == upper_separate
        v = lower_tied
        # A single table. All guards pay only identity. Separate rows keep
        # their uniform shares. Tied rows after the first pay only identity.
        tied_val = min([F(3)] + [p[j] + (C[j + 1] if j < t else 0)
                                 for j in range(1, R + 1)])
        assert tied_val == p[t]
        tied.append(tied_val / v)
        separate.append(P / v)
        rounds.append(dict(t=t, common_primal_and_dual=str(v),
                           fixed_tied=float(tied[-1]), fixed_separate=float(separate[-1])))
    assert min(tied) <= 1 / H <= upper < min(separate) <= 1
    return dict(R=R, guard_log2_D=[g.bit_length() - 1 for g in guards],
                data_log2_D=[D[i].bit_length() - 1 for i in D],
                data_capacities=[str(C[i]) for i in C],
                data_deadlines=rounds, best_tied_interval=[float(min(tied)), float(upper)],
                fixed_separate_min=float(min(separate)), inverse_harmonic=str(1 / H))


if __name__ == "__main__":
    print(json.dumps(dict(blocks=[check_block(k) for k in (2, 3, 5)],
                          guards=[check_statuses(d) for d in (1, 2, 3)]),
                     sort_keys=True, indent=2))
