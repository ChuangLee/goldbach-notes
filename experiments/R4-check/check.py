"""Recompute the finite R4 checks. Run with Python 3 and NumPy, without network."""
import csv
import json
from collections import defaultdict
from fractions import Fraction
from math import exp, factorial, gcd, isqrt, log, prod
from pathlib import Path

import numpy as np


OUT = Path(__file__).resolve().parent


def root(n, k):
    """Floor of the positive kth root using integers only."""
    low, high = 0, 1 << ((n.bit_length() + k - 1) // k)
    while high - low > 1:
        mid = (low + high) // 2
        if mid**k <= n:
            low = mid
        else:
            high = mid
    return high if high**k <= n else low


def sieve(limit):
    index = np.arange(limit + 1, dtype=np.int32)
    least = index.copy()
    primes = np.ones(limit + 1, dtype=bool)
    primes[:2] = False
    for p in range(2, isqrt(limit) + 1):
        if primes[p]:
            primes[p*p::p] = False
    for p in np.flatnonzero(primes[:isqrt(limit) + 1])[::-1]:
        least[p*p::p] = p
    # Count multiplicity by prime powers, separately from the least-factor sieve.
    omega = np.zeros(limit + 1, dtype=np.int8)
    for p in map(int, np.flatnonzero(primes)):
        power = p
        while power <= limit:
            omega[power::power] += 1
            power *= p
    return primes, least, omega


def singular_partial(n, least, twice_c2):
    result = twice_c2
    while n > 1:
        p = int(least[n])
        if p > 2:
            result *= (p - 1) / (p - 2)
        while n % p == 0:
            n //= p
    return result


def four_and_three(n, primes, least, omega, twice_c2):
    lo, hi = (n + 2) // 3, 2*n // 3
    part = slice(lo, hi + 1)
    p = primes[part]
    factors = omega[part]
    rough = least[part] > root(n // 4, 3)
    odd = rough & (factors % 2 == 1)
    triple = rough & (factors == 3)
    assert np.array_equal(odd, p | triple)
    def reflect(a, b):
        return int(np.count_nonzero(a & b[::-1]))
    aa, ta, pa = reflect(odd, odd), reflect(triple, odd), reflect(p, odd)
    pp, tt = reflect(p, p), reflect(triple, triple)
    assert aa - 2*ta == pp - tt == pa - ta
    # At the other cutoff, sum the logarithms over actual primes on the first end.
    q_rough = least[part][::-1] > isqrt(isqrt(n))
    mask = p & q_rough
    partner_omega = factors[::-1]
    def log_mass(condition):
        return float(np.log(lo + np.flatnonzero(condition)).sum())
    mass = log_mass(mask & (partner_omega % 2 == 1))
    b3 = log_mass(mask & (partner_omega == 3))
    assert abs(mass - b3 - log_mass(p & p[::-1])) < 1e-8 * max(1, pp)
    m_upper = singular_partial(n, least, twice_c2) * (hi - lo + 1) / log(n)
    # Product over all integers beyond 10^6 bounds the omitted prime product below.
    lower_ratio = mass / m_upper
    upper_ratio = lower_ratio / (1 - 1e-6)
    assert upper_ratio < 0.5 or lower_ratio >= 0.5
    return (aa, ta, pa, tt, pp, pp - tt), lower_ratio, b3 / m_upper


def constant_interval():
    # Evaluate the moments of W on the triangle by its multinomial expansion.
    bounds = []
    for order in range(11):
        moment = Fraction(0)
        for i in range(order + 1):
            for j in range(order - i + 1):
                for k in range(order - i - j + 1):
                    h = order - i - j - k
                    a, b, c = i + j + h, i + k + h, j + k + h
                    coef = Fraction(factorial(order), 2**order * factorial(i) *
                                    factorial(j) * factorial(k) * factorial(h))
                    moment += coef * Fraction(2*factorial(a)*factorial(b)*factorial(c),
                                               factorial(a+b+c+2))
        bounds.append((bounds[-1] if bounds else 0) + (-1)**order * moment/6)
    low, high = bounds[9:11]
    ratio = Fraction('6.78273257') / 2
    assert Fraction('0.49927923') < ratio * low < ratio * high < Fraction('0.49927925')
    return {'J9': str(low), 'J10': str(high), '4J_upper': float(4*high),
            'KJ_over_2': [float(ratio*low), float(ratio*high)]}


def bins_check():
    b = 12
    def status(i, j):
        # t_i = (6+i)/36. Check both half-open endpoints exactly.
        high = (6+i) + 2*(6+j)
        low = high - 3
        if high < 36:
            return '✓'
        if high == 36:
            return '边'
        return '部' if low < 36 else '×'
    def density(i):
        def primitive(k):
            return log((6+k)/(30-k))
        return primitive(i) - primitive(i-1)
    rows, n_good, good_mass, total_mass = {}, 0, 0, 0
    for i in range(1, b-2):
        pairs = []
        for j in range(i+2, b):
            pair = status(i, j) + status(j, i)
            pairs.append(pair)
            total_mass += 2*density(i)*density(j)
            if '✓' in pair:
                n_good += 2
                good_mass += 2*density(i)*density(j)
        rows[str(i)] = pairs
    return {'rows': rows, 'good_ordered': n_good, 'ordered': (b-2)*(b-3),
            'fraction_of_retained_mass': good_mass / total_mass}


def table_audit(n, b_values, primes, least, omega, cell_records):
    lo, hi = (n + 2)//3, 2*n//3
    u = np.arange(lo, hi + 1, dtype=np.int32)
    small = least[lo:hi+1]
    prime = primes[lo:hi+1]
    semi = (omega[lo:hi+1] == 2) & (small != u // small)
    eligible = (semi | prime) & (small > root(n, 6)) & (np.gcd(u, n) == 1)
    eligible &= eligible[::-1].copy()
    f = np.where(prime[eligible], 0, small[eligible])
    t = int(((f == 0) & (f[::-1] == 0)).sum())
    c = len(f)
    u_margin = int((f == 0).sum())
    v_margin = int((f[::-1] == 0).sum())
    same_semi = int(((f > 0) & (f[::-1] > 0)).sum())
    assert c*t == u_margin*v_margin + c*same_semi - (c-u_margin)*(c-v_margin)
    sign = np.where(f > 0, 1, -1)
    assert 4*(c*t-u_margin*v_margin) == c*int(sign @ sign[::-1])-int(sign.sum())**2
    no_pp = (f > 0) | (f[::-1] > 0)
    for b in b_values:
        cuts = [root(n**(b + 2*k) - 1, 6*b) + 1 for k in range(1, b)]
        left = np.where(f == 0, 0, 1 + np.searchsorted(cuts, f, side='right'))
        right = left[::-1]
        idx = np.arange(b + 1)
        keep = (idx > 0) & (idx < b)
        retained = keep[:, None] & keep & (abs(idx[:, None] - idx) >= 2)
        semi_cells = (idx[:, None] > 0) & (idx > 0)
        def aggregate(x, y):
            count = np.bincount((b + 1)*x + y, minlength=(b+1)**2).reshape(b+1, b+1)
            pred = np.outer(count.sum(1), count.sum(0))
            deficit = pred - len(x)*count
            return (count, int(deficit[retained].sum()), int(deficit[semi_cells & ~retained].sum()),
                    int(pred[retained].sum()), int(count[retained].sum()))
        cells, d, out_d, pg, hg = aggregate(left, right)
        ref = cell_records[n, b]
        assert cells[1:, 1:].tolist() == ref['H']
        assert cells.sum(1)[1:].tolist() == ref['A']
        assert cells.sum(0)[1:].tolist() == ref['B']
        _, new_d, _, _, _ = aggregate(left[no_pp], right[no_pp])
        assert d + out_d == u_margin*v_margin - c*t
        assert Fraction(new_d,c-t) - Fraction(d,c) == Fraction(t*pg, c*(c-t))
        yield {'N': n, 'b': b, 'C': c, 'U': u_margin, 'V': v_margin, 'T11': t,
               'T22': same_semi, 'D_times_C': d, 'Dout_times_C': out_d,
               'Mstar_times_C': u_margin*v_margin, 'H_G': hg, 'P_G_times_C': pg,
               'Droll_D_over_M': new_d / ((u_margin-t)*(v_margin-t))}


def divisors_and_mu(n):
    ds = [d for d in range(1, n+1) if n % d == 0]
    mob = {1: 1}
    for d in ds[1:]:
        mob[d] = -sum(m for a, m in mob.items() if d % a == 0)
    return ds, mob


def kernel_check():
    max_err, checked, layer = 0., 0, []
    for n in (80, 126, 512, 1082, 2002):
        d0 = root(n**12, 25)
        hits = outside = abs_outside = short_outside = 0.
        for v in range((n+2)//3, 2*n//3 + 1):
            if gcd(v, n) != 1:
                continue
            ds, mu = divisors_and_mu(v)
            terms = [mu[v//q] * log(v//q) for q in ds if v//q > d0
                     and mu[q] and gcd(q, v//q) == 1]
            short = -sum(mu[d]*log(d) for d in ds if d <= d0)
            pp_weight = log(v) if len(ds) == 2 else 0.
            reduced = mu[v]**2 * (short - pp_weight)
            max_err = max(max_err, abs(sum(terms) - reduced))
            checked += 1
            # Compute the exterior weight by trial division on the prime-power side.
            m = n - v
            if m < 2:
                continue
            first = next((p for p in range(2, isqrt(m)+1) if m % p == 0), m)
            while m % first == 0:
                m //= first
            if m != 1:
                continue
            weight = log(first)
            hits += weight * sum(terms)
            if ds[1] <= 5:
                outside += weight * sum(terms)
                abs_outside += weight * sum(map(abs, terms))
                short_outside += weight * mu[v]**2 * short
        assert abs(outside-short_outside) < 1e-8
        layer.append([n, hits, outside, abs_outside])
    assert max_err < 1e-12
    return {'unit_centres_checked': checked, 'max_term_error': max_err,
            'N_H_nonrough_signed_nonrough_absolute': layer}


def target_average(x, least, omega, twice_c2):
    # b=4, ordered cells (1,3). Enumerate independent endpoints in the physical region.
    b, i, j = 4, 1, 3
    nums = np.arange((x+2)//3, 4*x//3 + 1, dtype=np.int64)
    small = least[nums]
    semis = nums[(omega[nums] == 2) & (small != nums//small)]
    def cut(p, n, k):
        a = int(p)**(6*b)
        return a > int(n)**b and int(n)**(b+2*(k-1)) <= a < int(n)**(b+2*k)
    # Freeze only a superset for speed. Test the actual bounds at u+v in each pair.
    def pool(k):
        return [int(u) for u in semis if int(least[u])**(6*b) >= x**(b+2*(k-1))
                and int(least[u])**(6*b) < (2*x)**(b+2*k)]
    count = 0
    from bisect import bisect_left, bisect_right
    vs = pool(j)
    for u in pool(i):
        start = bisect_left(vs, max((u+1)//2, x+1-u))
        stop = bisect_right(vs, min(2*u, 2*x-u))
        for v in vs[start:stop]:
            n = u+v
            if n % 2 == 0 and gcd(u,v) == 1 and cut(least[u], n, i) and cut(least[v], n, j):
                count += 1
    sum_q = sum(singular_partial(n, least, twice_c2) * (2*n//3-(n+2)//3+1) / log(n)**2
                for n in range(x+2, 2*x+1, 2))
    def density(k):
        left, right = (b+2*(k-1))/(6*b), (b+2*k)/(6*b)
        return log(right*(1-left)/(left*(1-right)))
    scale = x*x/(2*log(x)**2)
    return {'X': x, 'sum_H13': count, 'sum_Q': sum_q,
            'area_scale': scale, 'sum_H_over_di_dj_scale': count/(density(i)*density(j)*scale)}


def proxy_average(x, primes, least):
    """Direct T12 star sum for b=4 and cells (1,3), before any asymptotic replacement."""
    ps = list(map(int, np.flatnonzero(primes[:int(log(2*x)**3) + 2])))
    small_r = [p for p in ps if p**4 < 2*x and p**6 > x]
    small_s = [p for p in ps if p**12 < (2*x)**5 and p**3 > x]
    true_count = 0
    signed, absolute = 0., 0.
    for n in range(x+2, 2*x+1, 2):
        lo, hi = (n+2)//3, 2*n//3
        w = int(log(n)**3)
        vw = prod(1-1/p for p in ps if p <= w)
        rs = [r for r in small_r if r**4 < n < r**6 and n % r]
        ss = [s for s in small_s if s**12 < n**5 and n <= s**3 and n % s]
        discrepancy, expanded = 0., 0.
        for r in rs:
            first = (lo+r-1)//r
            for s in ss:
                # The first cofactor lies in one residue class modulo s.
                a = first + (n*pow(r, -1, s)-first) % s
                v1, v2 = 1/(vw*log(n/r)), 1/(vw*log(n/s))
                for left in range(a, hi//r + 1, s):
                    right = (n-r*left)//s
                    p1, p2 = int(primes[left]), int(primes[right])
                    g1 = v1 if left == 1 or least[left] > w else 0.
                    g2 = v2 if right == 1 or least[right] > w else 0.
                    discrepancy += (p1-g1)*(p2-g2)
                    expanded += p1*p2 - g1*p2 - p1*g2 + g1*g2
                    if p1 and p2 and left > r and right > s and gcd(r*left, n) == 1:
                        true_count += 1
        assert abs(discrepancy-expanded) < 1e-8
        signed += discrepancy
        absolute += abs(discrepancy)
    return {'X': x, 'sum_H13_from_star': true_count, 'sum_E13': signed, 'sum_abs_E13': absolute}


def subpower_sample(n, alpha, primes, least, omega):
    lo, hi = (n+2)//3, 2*n//3
    u = np.arange(lo, hi+1)
    partner = n-u
    y = exp(log(n)**alpha)
    selected = primes[u] & (least[partner] > y)
    weights = np.log(u[selected])
    odd = omega[partner[selected]] % 2
    v = prod(1-1/(int(p)-1) for p in np.flatnonzero(primes[:int(y)+1]) if n % p)
    unsigned = float(weights.sum())
    signed = float(weights @ (1-2*odd))
    odd_mass = float(weights @ odd)
    assert abs(unsigned - signed - 2*odd_mass) < 1e-7
    return {'N': n, 'alpha': alpha, 'y': y, 'odd_mass': odd_mass, 'signed_mass': signed,
            'odd_divided_by_half_HV': 2*odd_mass / ((hi-lo+1)*v)}


def main():
    old = OUT.parent
    with (old/'T11-long/counts.csv').open() as fp:
        w_rows = list(csv.DictReader(fp))
    with (old/'T13-four/summary.csv').open() as fp:
        d_rows = list(csv.DictReader(fp))
    limit = max(int(row['N']) for row in w_rows + d_rows)
    primes, least, omega = sieve(limit)
    odd_primes = np.flatnonzero(primes[3:1000001]).astype(float) + 3
    twice_c2 = float(2*np.prod(1-1/(odd_primes-1)**2))
    w_bad, half_bad, details = [], [], {}
    for row in w_rows:
        n = int(row['N'])
        counts, ratio, b3 = four_and_three(n, primes, least, omega, twice_c2)
        assert counts == tuple(int(row[k]) for k in ('AA','TA','PA','TT','PP','margin'))
        assert abs(ratio-float(row['O_over_M'])) < 2e-6
        if counts[-1] <= 0:
            w_bad.append(n)
        if ratio < 0.5:
            half_bad.append(n)
        if n in (6, 16, 20, 42, 44, 74):
            details[n] = [*counts, ratio, b3]
    assert len({int(r['N']) for r in w_rows}) == len(w_rows)
    lookup = {(int(r['N']), int(r['b'])): r for r in d_rows}
    with (old/'T13-four/cells.jsonl').open() as fp:
        cell_records = {(s['N'], s['b']): s for s in map(json.loads, fp)}
    assert cell_records.keys() == lookup.keys() and len(lookup) == len(d_rows)
    by_target = defaultdict(list)
    for n, b in lookup:
        by_target[n].append(b)
    ratios = []
    for n, bs in by_target.items():
        for row in table_audit(n, bs, primes, least, omega, cell_records):
            ref = lookup[n, row['b']]
            for key, value in row.items():
                if key == 'Droll_D_over_M':
                    assert abs(value - float(ref[key])) < 1e-12
                else:
                    assert value == int(ref[key])
            ratios.append((Fraction(row['D_times_C'],row['Mstar_times_C']), n, row['b']))
    def extreme(record):
        d, n, b = record
        return [str(d), n, b]
    averages = [target_average(x, least, omega, twice_c2) for x in (4096, 8192, 16384)]
    proxy = [proxy_average(a['X'], primes, least) for a in averages[:2]]
    for direct, independent in zip(proxy, averages):
        assert direct['sum_H13_from_star'] == independent['sum_H13']
    result = {'W_targets': len(w_rows), 'W_fail': w_bad, 'quarter_fail': half_bad,
              'AA_TA_PA_TT_PP_margin_O_over_M_B3_over_M': details,
              'D_tables': len(ratios), 'D_over_M_min': extreme(min(ratios)),
              'D_over_M_max': extreme(max(ratios)), 'boxes': bins_check(),
              'constant': constant_interval(), 'kernel': kernel_check(),
              'average_cells': averages, 'direct_proxy': proxy,
              'subpower_odd_mass': [subpower_sample(n, alpha, primes, least, omega)
                                    for n in (10000, 100000, 1000000) for alpha in (0.25, 0.4)]}
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == '__main__':
    main()
