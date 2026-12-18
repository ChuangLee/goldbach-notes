"""X133 independent checks. Run with python3 -B experiments/X133/audit/sign.py."""
from bisect import bisect_right
from cmath import exp, sqrt
from fractions import Fraction as Q
from functools import lru_cache
import hashlib
import json
from math import log, pi
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import lift


@lru_cache(None)
def prime_powers(q):
    out = []
    for p in range(2, q + 1):
        pk = 1
        while q % p == 0:
            pk *= p
            q //= p
        if pk > 1:
            out.append((p, pk))
        if q == 1:
            break
    return tuple(out)


def E(x):
    return exp(2j * pi * float(x % 1))


@lru_cache(None)
def c(u):
    v = Q(1)
    for p, pk in prime_powers(u.denominator):
        if p != pk:
            return Q(0)
        v /= 1 - p
    return v


@lru_cache(None)
def phase(u, g):
    q = u.denominator
    power = 0
    for p, pk in prime_powers(q):
        if p == pk and p > 2:
            j = (u.numerator * pow(q // p, -1, p)) % p
            power += int(j == 1) - int(j == p - 1)
    return E(Q(power, g))


def corrections(u, g, lam, two):
    u %= 1
    s, s2 = phase(u, g), phase((2 * u) % 1, g)
    if c(u):
        return lam * c(2 * u) / (4 * c(u)) * (s - s2 / s), 0j
    if not two or not c(2 * u) or abs(1 - s2) < 1e-10:
        return 0j, 0j
    assert g == 2
    key = min(u, (-u) % 1, (u + Q(1, 2)) % 1, (Q(1, 2) - u) % 1)
    z = sqrt(lam * float(c(2 * u)))
    return 0j, {key: z, (-key) % 1: z.conjugate(),
                (key + Q(1, 2)) % 1: -z,
                (Q(1, 2) - key) % 1: -z.conjugate()}[u]


def inverse(spectrum):
    m = len(spectrum)
    roots = [E(Q(-j, m)) for j in range(m)]
    ans = [sum(z * roots[(j*i) % m] for j, z in enumerate(spectrum)) / m
           for i in range(m)]
    assert max(abs(z.imag) for z in ans) < 1e-10
    return [z.real if abs(z.real) > 1e-12 else 0. for z in ans]


@lru_cache(None)
def profiles(m, g, lam, two):
    us = [Q(j, m) for j in range(m)]
    s = [phase(u, g) for u in us]
    a, d = zip(*(corrections(u, g, lam, two) for u in us))
    return inverse(s), inverse(a), inverse(d), inverse([v * c(u) for u, v in zip(us, s)])


def checks():
    # The first order is the common gcd. When two is true, the third type
    # h=4, epsilon=lambda/3 is also tested with the same correction.
    trials = [(2, 1, True), (2, -1, True), (2, 0, False),
              (4, 3, False), (5, -4, False), (9, 8, False), (35, 0, False)]
    out = []
    for g, lam, two in trials:
        count = 0
        smallest = 1
        for m in (6, 12, 20, 36, 60, 84, 100, 120, 420):
            _, delta, d, nu = profiles(m, g, lam, two)
            assert all(x == 0. for row in (delta, d, nu) for x in row[::2])
            assert min(nu[1::2]) > 0
            smallest = min(smallest, min(nu[1::2]))
            if m % 12 == 0:
                for down, orig in zip(profiles(12, g, lam, two), profiles(m, g, lam, two)):
                    assert max(abs(a - b) for a, b in zip(down, lift.fold(orig, 12))) < 1e-9
            for j in range(m):
                u = Q(j, m)
                a, b = corrections(u, g, lam, two)
                s, ss = phase(u, g), phase((2 * u) % 1, g)
                for h in (g, 2*g):
                    assert abs(s**h - 1) < 1e-9
                    # Divide the first-order difference by h * c(u)^(h-2).
                    if c(u):
                        z = a / s * c(u) + lam * c(2*u) / 4 * (ss / s**2 - 1)
                        assert abs(z) < 1e-9
                    elif h == 2:
                        assert abs(b**2 + lam * c(2*u) / 2 * (ss - 1)) < 1e-9
                    count += 1
        out.append(dict(g=g, lam=lam, terms=count, min_mass=round(smallest, 11)))
    return out


def root_test():
    # Enumerate transitions in (4), including p dividing the order.
    seen, proper = 0, 0
    for p in (5, 7, 11, 13):
        for h in (2, 3, 4, 5, 6, 7, 10, 11, 13, 14, 35):
            roots = [E(Q(j, h)) for j in range(h)]
            for lam in (0, h-1, 1-h, 0.8):
                for b in range(p):
                    for z in roots:
                        seen += 1
                        states = [z]
                        for step in range(p):
                            u = Q(pow(2, step, p), p)
                            states = [w for v in states for w in roots
                                      if abs(E(b*u) - v*E(3*u) - lam/4*(v - w/v)) < 1e-9]
                            if not states or pow(2, step+1, p) == 1:
                                break
                        ok = any(abs(w-z) < 1e-9 for w in states)
                        assert ok == (abs(z-E(Q(b-3, p))) < 1e-9)
                        proper += int(ok)
    return dict(candidates=seen, closed=proper)


def targets(m, g, lam, P, x, y, moments, full):
    U, a, d, _ = profiles(m, g, lam, g == 2)
    L = y - x
    targets_by_degree = []
    for r in range(3):
        vec = lift.conv(U, lift.group(P, m, x, L, r))
        targets_by_degree.append([v + d[i]*moments[r] + (a[i] if full and r == 0 else 0)
                                  for i, v in enumerate(vec)])
    return targets_by_degree


def infeasibility(W, L, moments):
    k, m1, m2 = moments
    z = [v/L for v in W]
    for lo, hi in [(sum(z[:k]), sum(z[-k:]))]:
        if not lo <= m1 <= hi:
            return dict(r=1, attainable=[round(lo,8), round(hi,8)])
    best = (-1e12, None)
    for count in (k, len(z)-k):
        for a,b in zip(W, W[count:]):
            slope = (a+b)/L
            values = sorted(x*x-slope*x for x in z)
            lo, hi = sum(values[:k]), sum(values[-k:])
            want = m2 - slope*m1
            gap = max(lo-want, want-hi)
            if gap > best[0]:
                best = (gap, dict(r=2, slope_num=a+b, slope_den=L,
                                  attainable=[round(lo,8), round(hi,8)], want=round(want,8)))
    return best[1] if best[0] > 1e-6 else None


def extra_hole(A, end, forbidden):
    stack = bytearray((end + 8)//8)
    for a in A:
        stack[a//8] |= 1 << (a % 8)
    bits = int.from_bytes(stack, 'little')
    holes = ((1 << (end - end%2 + 2))-1)//3
    for t in forbidden:
        holes &= ~(1 << t)
    # First use some dispersed points so that systematic rounding cannot
    # keep a large block of candidate holes for a long time.
    for a in A[1::91]:
        holes &= ~(bits << a)
    for a in A:
        if holes.bit_length() <= 2*a:
            break
        holes &= ~(bits << a)
    return holes.bit_length()-1


def integer_replay(g, lam, use_d=True, menu=(50,63,72), switch=60):
    end = 95**3
    T = [2*j**3 for j in menu]
    mask = lift.sieve(end)
    P = [p for p in range(3, end + 1, 2) if mask[p]]
    A, profile_sum = set(), 0.
    m = stable = 6 if switch else 12
    e = [0.]*m
    max_gap = greatest_error = 0.
    repairs = []
    history = []
    for j in range(47, 95):
        if j == switch:
            m = 12
            history.append(dict(from_m=stable, to_m=m, at=j**3))
        x = j**3 if j > 47 else 0
        y = (j+1)**3
        L = y - x
        if j == switch:
            pred = targets(m, g, lam, P[:bisect_right(P, x)], 0, x,
                           (profile_sum, 0., 0.), True)[0]
            e = [v-w for v, w in zip(lift.group(A, m, 0, 1, 0), pred)]
            history[-1]['initial_l1'] = round(sum(map(abs, e)), 5)
        moments = [0., 0., 0.]
        if g == 2 and use_d:
            for n in range(max(x+1, 2), y+1):
                f = (pi*n*log(n))**-.5
                z = (n-x) / L
                moments[0] += f
                moments[1] += f*z
                moments[2] += f*z*z
            profile_sum += moments[0]
        ps = P[bisect_right(P, x):bisect_right(P, y)]
        Y = targets(m, g, lam, ps, x, y, moments, x == 0)
        old = lift.spread(lift.fold(e, stable), m)
        v = [a-b for a, b in zip(e, old)]
        step = min([1.] + [.08*Y[0][i]/abs(v[i]) for i in range(1, m, 2) if abs(v[i]) > 1e-6])
        counts = [round(a-b-step*c) for a, b, c in zip(Y[0], old, v)]
        e = [a+b-c for a, b, c in zip(e, counts, Y[0])]
        top = lift.spread(lift.fold(e, stable), m)
        if stable != m and step == 1:
            history[-1].update(done=y, remaining_l1=round(sum(map(abs, e)), 5))
            stable = m
        for i in range(1, m, 2):
            lo = x+1+(i-1-x) % m
            # All excluded sums have their midpoint at a block boundary.
            W = [v-x for v in range(lo, y+1, m)
                 if v > 1 and not mask[v] and 2*v not in T and all(t-v not in A for t in T)]
            target = [counts[i], Y[1][i]+top[i], Y[2][i]+top[i]]
            try:
                chosen, gap, err = lift.choose(W, target, L, repairs)
            except AssertionError as exc:
                raise RuntimeError((g, lam, use_d, j, m, i, len(W), target, infeasibility(W, L, target))) from exc
            A.update(x+v for v in chosen)
            max_gap, greatest_error = max(max_gap, gap), max(greatest_error, err)
        q = P[:bisect_right(P, y)]
        pred = targets(m, g, lam, q, 0, y, (profile_sum, 0., 0.), True)[0]
        true_e = [a-b for a, b in zip(lift.group(A, m, 0, 1, 0), pred)]
        assert max(abs(a-b) for a, b in zip(e, true_e)) < 1e-6
    assert stable == 12 and not any(t-v in A for v in A for t in T)
    A = sorted(A)
    last_hole = extra_hole(A, end, T)
    assert last_hole < min(T), (g, lam, last_hole)
    out = dict(g=abs(g), phase_sign=1 if g > 0 else -1, lam=lam, profile=use_d, initial_m=6 if switch else 12, upto=end, forbidden=T,
               largest_other_hole=last_hole, count=len(A),
               P_count=len(P), switch=history, max_gap=round(max_gap, 8),
               max_first_error=round(greatest_error, 8), finite_repairs=len(repairs),
               hash=hashlib.sha256(','.join(map(str, A)).encode()).hexdigest())
    if g == 2:
        def normalized_table(S, X):
            arr = lift.pairs(S, 12, X)
            for v in S[:bisect_right(S, X//2)]:
                arr[(2*v) % 12] += lam * (X-2*v)**4
            return arr
        scales = {}
        for X in (360000, end):
            a, p = normalized_table(A, X), normalized_table(P, X)
            gap = [v-w for v, w in zip(a, p)]
            den = X**4 * bisect_right(P, X)
            scales[X] = [round(sum(map(abs, lift.fold(gap, m))) / den, 8) for m in (6, 12)]
        out['m6_m12_l1_over_prime_count'] = scales
    return out


def trials():
    for g, lam, use_d in [(2, 1, True), (2, 1, False), (2, -1, True), (2, -1, False)]:
        yield integer_replay(g, lam, use_d)
        yield integer_replay(g, lam, use_d, switch=None)
    try:
        yield integer_replay(5, -4, False)
    except RuntimeError as err:
        g, lam, use_d, j, m, i, count, moments, witness = err.args[0]
        if (j,m,i) != (62,12,11):
            raise
        yield dict(g=g, phase_sign=1, lam=lam, forbidden=[2*r**3 for r in (50,63,72)],
                   solver_stopped=[j,m,i], slots=count, moments=[round(v,8) for v in moments], witness=witness)
    # Negative g inside the computation chooses conjugate local phases.
    yield integer_replay(-5, -4, False)
    yield integer_replay(-5, -4, False, (53,65,74))


if __name__ == '__main__':
    print(json.dumps(dict(profile_checks=checks(), phase_closure=root_test(),
                          integer_trials=list(trials())), indent=2))
