"""Finite checks for the rough parity certificates in notes/14. Python 3 + NumPy."""

import csv
import math
from pathlib import Path

import numpy as np


OUT = Path(__file__).resolve().parent
SCAN_END = 32_768
# Powers of two, their neighbours, primorials, cube diagonals and decimal targets.
FIXED = (98, 512, 16_384, 30_030, 98_302, 131_070, 131_072,
         510_510, 524_288, 1_000_000, 2 * 1_000_003, 2 * 101**3, 2_345_678, 3_141_592,
         4_194_304, 5_398_706, 7_654_322, 8_388_608, 2 * 163**3, 9_699_690,
         9_999_976)
FORMULA_TARGETS = (32, 46, 98, 128, 180, 250, 430, 512, 728, 1002, 1430, 2002, 8192)
TWIN_PRIME_CONSTANT = 0.6601618158468696


def root_floor(n, k):
    estimate = int(n**(1 / k))
    while (estimate + 1)**k <= n:
        estimate += 1
    while estimate**k > n:
        estimate -= 1
    return estimate


def tables(limit):
    """Least prime and Ω by sieving and dyadic recursion. Independent Eratosthenes."""
    least = np.zeros(limit + 1, dtype=np.int32)
    for p in range(2, math.isqrt(limit) + 1):
        if least[p] == 0:
            block = least[p*p::p]
            block[block == 0] = p
    primes = np.flatnonzero(least[2:] == 0) + 2
    least[primes] = primes
    omega = np.zeros(limit + 1, dtype=np.uint8)
    lo = 2
    while lo <= limit:
        hi = min(2 * lo, limit + 1)
        n = np.arange(lo, hi, dtype=np.int32)
        omega[lo:hi] = omega[n // least[lo:hi]] + 1
        lo = hi
    flags = bytearray(b'\x01') * (limit + 1)
    flags[:2] = b'\x00\x00'
    for d in range(2, math.isqrt(limit) + 1):
        if flags[d]:
            flags[d*d::d] = bytes((limit - d*d) // d + 1)
    ref = np.frombuffer(flags, dtype=np.uint8)
    ref_primes = np.flatnonzero(ref).astype(np.int32)
    assert np.array_equal(primes, ref_primes)
    return least, omega, ref, ref_primes


def singular(n, least):
    value = 2 * TWIN_PRIME_CONSTANT
    while n > 1:
        p = int(least[n])
        if p > 2:
            value *= (p - 1) / (p - 2)
        while n % p == 0:
            n //= p
    return value


def overlap(f, g):
    return int(np.count_nonzero(f & g[::-1]))


def twin(f, g):
    return int(np.count_nonzero(f[:-2] & g[2:]))


def model_controls(n, lo, prime, triple, odd, rough, om, ta, tt, pp):
    aa = twin(odd, odd)
    at, ta2 = twin(odd, triple), twin(triple, odd)
    pt, tp = twin(prime, triple), twin(triple, prime)
    tt2, pp2 = twin(triple, triple), twin(prime, prime)
    gap = aa - ta2 - at
    assert gap == pp2 - tt2 and at == pt + tt2 and ta2 == tp + tt2

    # Double the retained endpoint, erase its partner, alternate choices by the lower end.
    # The diagonal is erased. No spectral statement is needed for this finite model.
    w = prime.astype(np.int8)
    pairs = np.flatnonzero(prime & prime[::-1])
    left = pairs[pairs < len(w) - 1 - pairs]
    side = (np.arange(len(left)) % 2).astype(np.int8)
    w[left] = 2 * side
    w[len(w) - 1 - left] = 2 * (1 - side)
    diag = int(prime[len(w) // 2])
    w[len(w) // 2] = 0
    single = int(w[odd[::-1]].sum()) - ta
    self_count = int((w * w[::-1]).sum())
    assert self_count == 0 and single == pp - diag - tt
    assert int(w[triple[::-1]].sum()) == overlap(prime, triple)

    v = np.arange(lo, lo + len(prime), dtype=np.int32)
    fake = (om % 2 == 0) & (v > 1)
    for ell in (2, 3, 5, 7, 11):
        fake &= v % ell != 0
    assert not np.any(fake & (prime | triple))
    nf, np0 = int(fake.sum()), int(prime.sum())
    fa, ff = overlap(fake, odd), overlap(fake, fake)
    rough_even = rough & (om % 2 == 0) & (v > 1)
    assert not np.any(rough_even & (prime | triple))
    n_even = int(rough_even.sum())
    even_a, even_even = overlap(rough_even, odd), overlap(rough_even, rough_even)
    # Use integer numerators so signs do not depend on floating-point rounding.
    return dict(N=n, twin_AA=aa, twin_AT=at, twin_TA=ta2, twin_PT=pt, twin_TP=tp,
                twin_PP=pp2, twin_TT=tt2, twin_margin=gap, diluted_diag=diag,
                diluted_single=single, diluted_self=self_count, diluted_double=-tt,
                fake_num=nf, prime_num=np0, fake_FA=fa, fake_FF=ff,
                fake_single_num=np0*fa-nf*ta if nf else None,
                fake_double_num=np0*np0*ff-nf*nf*tt if nf else None,
                rough_even_count=n_even, rough_even_A=even_a, rough_even_self=even_even,
                rough_even_single_num=np0*even_a-n_even*ta if n_even else None,
                rough_even_double_num=np0*np0*even_even-n_even*n_even*tt if n_even else None)


def measure(n, least, omega, ref, ref_primes, controls):
    lo, hi = (n + 2) // 3, 2*n // 3
    assert lo + hi == n
    sl = slice(lo, hi + 1)
    om = omega[sl]
    prime = om == 1
    z = root_floor(n // 4, 3)
    assert 4*z**3 <= n < 4*(z+1)**3
    rough = least[sl] > z
    triple = rough & (om == 3)
    odd = rough & (om % 2 == 1)
    assert np.array_equal(odd, prime | triple)
    aa, ta = overlap(odd, odd), overlap(triple, odd)
    tt, pp = overlap(triple, triple), overlap(prime, prime)
    pa = overlap(prime, odd)
    margin = aa - 2*ta
    assert margin == pp - tt == pa - ta
    refp = ref_primes[ref_primes.searchsorted(lo):ref_primes.searchsorted(hi, side='right')]
    assert pp == int(ref[n - refp].sum())

    z4 = math.isqrt(math.isqrt(n))
    rough4 = least[sl] > z4
    triple4 = rough4 & (om == 3)
    odd4 = rough4 & (om % 2 == 1)
    assert np.array_equal(odd4, prime | triple4)
    logs = np.log(refp.astype(np.float64))
    t4 = float(logs[triple4[n - refp - lo]].sum())
    o4 = float(logs[odd4[n - refp - lo]].sum())
    p4 = float(logs[prime[n - refp - lo]].sum())
    assert math.isclose(o4-t4, p4, rel_tol=1e-12, abs_tol=1e-9)
    reference = singular(n, least) * (hi-lo+1) / math.log(n)
    row = dict(N=n, sample='scan+fixed' if n <= SCAN_END and controls else
               ('fixed' if controls else 'scan'), P=int(prime.sum()), T=int(triple.sum()),
               AA=aa, TA=ta, PA=pa, TT=tt, PP=pp, margin=margin,
               B3_over_M=t4/reference, O_over_M=o4/reference)
    if not controls:
        return row, None
    control = model_controls(n, lo, prime, triple, odd, rough, om, ta, tt, pp)
    edge = n / math.log(n)
    assert abs(edge - round(edge)) > 1e-8
    start = math.ceil(edge)
    wide = slice(start, n - start + 1)
    wide_rough = least[wide] > z
    wide_prime = omega[wide] == 1
    wide_triple = wide_rough & (omega[wide] == 3)
    wide_odd = wide_rough & (omega[wide] % 2 == 1)
    assert np.array_equal(wide_odd, wide_prime | wide_triple)
    wide_pp = overlap(wide_prime, wide_prime)
    wide_tt = overlap(wide_triple, wide_triple)
    wide_gap = overlap(wide_odd, wide_odd) - 2*overlap(wide_triple, wide_odd)
    assert wide_gap == wide_pp - wide_tt
    control.update(wide_prime_pairs=wide_pp, wide_triple_pairs=wide_tt, wide_margin=wide_gap)
    return row, control


def trial(n):
    factors = []
    d = 2
    while d*d <= n:
        while n % d == 0:
            factors.append(d)
            n //= d
        d += 1
    if n > 1:
        factors.append(n)
    return factors


def convolution(a, b):
    n = len(a) - 1
    c = [0] * (n + 1)
    for d in range(1, n + 1):
        if a[d]:
            for k in range(1, n // d + 1):
                c[d*k] += a[d]*b[k]
    return c


def arithmetic_checks(limit, least, omega):
    one = [0]+[1]*limit
    mu = [0]*(limit + 1)
    mangoldt = [0.]*(limit + 1)
    for n in range(1, limit + 1):
        f = trial(n)
        assert len(f) == omega[n] and (f[0] if f else 0) == least[n]
        if len(set(f)) == len(f):
            mu[n] = (-1)**len(f)
        if len(set(f)) == 1:
            mangoldt[n] = math.log(f[0])
    b = convolution(mu, mu)
    assert convolution(b, one) == mu
    return one, mu, b, mangoldt


def formula_check(n, one, mu, b, mangoldt):
    # HB for μ with k=3 and n <= N. This also checks the endpoint of the cutoff.
    one = one[:n+1]
    k = root_floor(n, 3)
    u = mu[:k+1] + [0]*(n-k)
    u2one = convolution(convolution(u, u), one)
    u3two = convolution(convolution(u2one, u), one)
    hb = [3*a-3*c+e for a, c, e in zip(u, u2one, u3two)]
    assert hb == mu[:n+1]
    d0 = root_floor(n**12, 25)
    cols = [q for q in range(1, (n-1)//d0+1) if mu[q] and math.gcd(q, n) == 1]
    phi = {q:sum(math.gcd(q, j) == 1 for j in range(1, q+1)) for q in cols}
    active = [(i, mangoldt[i], mu[n-i]) for i in range(1, n) if mangoldt[i]]
    raw_direct, center_direct = [], []
    r_direct = []
    boundary = 0
    for i, ln, sign in active:
        v = n-i
        for q in cols:
            if v == q*d0 and sign:
                boundary += 1
            if v <= q*d0:
                continue
            weight = mu[q]*ln*sign*math.log(q/v)
            hit = int(v % q == 0)
            center_direct.append(weight/phi[q])
            r_direct.append(weight*(hit-1/phi[q]))
            if hit:
                raw_direct.append(weight)
    banks = ({2,3}, {5,7}, {11,13,17,19})
    def tagged(t):
        return sum(any(n % p and t % p == 0 for p in bank) for bank in banks) >= 2
    raw_parts = [0.] * 4
    center = 0.
    for q in cols:
        center += mu[q]/phi[q] * math.fsum(mangoldt[n-v]*mu[v]*math.log(q/v)
                                          for v in range(q*d0+1, n))
        for cofactor in range(d0+1, (n-1)//q+1):
            if math.gcd(q, cofactor) == 1:
                part = 2*int(tagged(q)) + int(tagged(cofactor))
                raw_parts[part] -= mangoldt[n-q*cofactor]*mu[cofactor]*math.log(cofactor)
    raw = math.fsum(raw_parts)
    err = max(abs(raw - math.fsum(raw_direct)), abs(center - math.fsum(center_direct)),
              abs(raw - center - math.fsum(r_direct)))
    assert err < 2e-8
    row = dict(N=n, HB_Y=k, HB_last=n, D0=d0, triangle_raw=raw, triangle_center=center,
               triangle_R2=raw-center, triangle_error=err, boundary_nonzero=boundary,
               raw_neither=raw_parts[0], raw_only_cofactor=raw_parts[1],
               raw_only_q=raw_parts[2], raw_both=raw_parts[3], mod3_D=None,
               max_short=None, max_long=None, mod3_error=None)
    if n % 3:
        dcut = root_floor(n*n, 5)
        short = np.zeros(n)
        long = np.zeros(n)
        lm = np.asarray(mangoldt[:n])
        for d in range(1, n):
            if d % 3 and b[d]:
                out = short if d <= dcut else long
                for modulus, sign in [(d, 1), (9*d, -1)]:
                    start = n % modulus or modulus
                    out[start::modulus] += sign*b[d]*lm[start::modulus]
        direct = np.zeros(n)
        for i, ln, sign in active:
            v = n - i
            direct[i] = -2*ln*sign*(int(v % 3 == 0) - 0.5)
            cf = v//3 if v % 3 == 0 else v
            assert math.isclose(direct[i], ln*int(v % 9 != 0)*mu[cf], abs_tol=1e-12)
        short = short.cumsum()
        long = long.cumsum()
        trace_error = float(np.max(np.abs(short + long - direct.cumsum())))
        assert trace_error < 2e-8
        row.update(mod3_D=dcut, max_short=float(np.max(np.abs(short))),
                   max_long=float(np.max(np.abs(long))), mod3_error=trace_error)
    return row



def rough_divisor_checks(least, omega, primes):
    targets = (98, 128, 512, 8192, 30_030, 131_072, 510_510, 1_048_576)
    cuts = (5, 11, 23)
    limit = max(targets)
    mu = np.ones(limit + 1, dtype=np.int8)
    lm = np.zeros(limit + 1)
    for entry in primes[primes <= limit]:
        p = int(entry)
        mu[p::p] *= -1
        if p*p <= limit:
            mu[p*p::p*p] = 0
        power = p
        while power <= limit:
            lm[power] = math.log(p)
            power *= p
    rows = []
    for n in targets:
        lo, hi = (n+2)//3, 2*n//3
        v = np.arange(lo, hi+1, dtype=np.int32)
        dcut = root_floor(n**12, 25)
        assert lo > max(max(cuts), dcut)
        external = lm[n-v].copy()
        external[np.gcd(n-v, n) != 1] = 0.
        prime_layer = -external*(omega[v] == 1)*np.log(v)
        short = np.zeros(len(v))
        # This computation uses the small divisors of v rather than its long factors.
        for d in range(2, dcut+1):
            if mu[d]:
                short[(-lo) % d::d] -= int(mu[d])*math.log(d)
        short *= external*mu[v]**2
        long = np.zeros(len(v))
        signed = np.zeros((len(cuts), 2, 2))
        absolute = np.zeros_like(signed)
        for q in range(1, hi//(dcut+1)+1):
            if mu[q] == 0 or math.gcd(q, n) != 1:
                continue
            k0 = max(dcut+1, (lo+q-1)//q)
            factors = np.arange(k0, hi//q+1, dtype=np.int32)
            factors = factors[np.gcd(q, factors) == 1]
            indices = q*factors-lo
            terms = external[indices]*mu[factors]*np.log(factors)
            long[indices] += terms
            for j, y in enumerate(cuts):
                qhit = int(q > 1 and least[q] <= y)
                khit = least[factors] <= y
                for kh, selected in ((0, ~khit), (1, khit)):
                    part = terms[selected]
                    signed[j,qhit,kh] += part.sum()
                    absolute[j,qhit,kh] += np.abs(part).sum()
        # At a prime complement only q=1 occurs, so the positive-log kernel is negative.
        is_prime = omega[v] == 1
        assert np.allclose(long[is_prime], prime_layer[is_prime], atol=2e-10)
        point_error = np.max(np.abs(long - short - prime_layer))
        assert point_error < 2e-10
        for j,y in enumerate(cuts):
            hit = least[v] <= y
            assert not np.any(hit & is_prime)
            h_hit = long[hit].sum()
            h_rough = long[~hit].sum()
            atom_rough = signed[j,0,0]
            atom_hit = signed[j,0,1] + signed[j,1,0] + signed[j,1,1]
            s_rough = short[~hit].sum()
            s_hit = short[hit].sum()
            prime_total = prime_layer.sum()
            err = max(abs(h_hit-s_hit), abs(h_rough-s_rough-prime_total),
                      abs(atom_hit-h_hit), abs(atom_rough-h_rough))
            assert err < 2e-7
            rows.append(dict(N=n, y=y, D=dcut, H=float(long.sum()),
                             H_rough=float(h_rough), H_hit=float(h_hit),
                             H_rough_atom_abs=absolute[j,0,0],
                             H_hit_atom_abs=absolute[j,0,1]+absolute[j,1,0]+absolute[j,1,1],
                             H_hit_after_v_abs=float(np.abs(long[hit]).sum()),
                             short_rough=float(s_rough), short_hit=float(s_hit),
                             prime_complement=float(prime_total),
                             rough_composite=float(long[(~hit) & (~is_prime)].sum()),
                             only_k=signed[j,0,1], only_k_abs=absolute[j,0,1],
                             only_q=signed[j,1,0], only_q_abs=absolute[j,1,0],
                             both=signed[j,1,1], both_abs=absolute[j,1,1],
                             point_error=float(point_error), total_error=float(err)))
    return rows


def write_csv(name, rows):
    with (OUT/name).open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: format(v, '.12g') if isinstance(v, float) else v
                             for k, v in row.items()})


def main():
    fixed = set(FIXED)
    targets = sorted(fixed | set(range(4, SCAN_END+1, 2)))
    least, omega, ref, ref_primes = tables(max(targets))
    arithmetic = arithmetic_checks(max(FORMULA_TARGETS), least, omega)
    checks = [formula_check(n, *arithmetic) for n in FORMULA_TARGETS]
    measurements, controls = [], []
    for n in targets:
        row, ctrl = measure(n, least, omega, ref, ref_primes, n in fixed)
        measurements.append(row)
        if ctrl is not None:
            controls.append(ctrl)
    write_csv('rough-divisors.csv', rough_divisor_checks(least, omega, ref_primes))
    write_csv('counts.csv', measurements)
    write_csv('controls.csv', controls)
    write_csv('identities.csv', checks)
    print(f'{len(measurements)} targets, {len(controls)} model controls, {len(checks)} identity checks')
    print('nonpositive margins:', [(r['N'], r['margin']) for r in measurements if r['margin'] <= 0])


if __name__ == '__main__':
    main()
