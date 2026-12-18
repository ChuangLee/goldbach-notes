"""Finite exact rational inputs for HIGH.md. Standard-library Decimal readout."""
import argparse
import json
from decimal import Decimal as D, localcontext, getcontext
from functools import lru_cache
from math import isqrt, prod
from pathlib import Path


CASES = (
    # Name, order m, seed primes (k-1), integer sum N, withheld node, descending Mersenne exponents.
    ("two", 1, (3,), 59, 3, (31,)),
    ("drift", 2, (3,), 59, 4, (31, 127)),
    ("interior", 2, (3,), 59, 2, (31, 127)),
    ("transfer", 3, (3, 5), 60, 6, (31, 127, 521)),
    ("four", 2, (3, 5, 7), 67, 1, (31, 127)),
)


def tiny_prime(n):
    return n >= 2 and not any(n % i == 0 for i in range(2, isqrt(n) + 1))


@lru_cache(maxsize=None)
def mersenne(e):
    assert e > 2 and tiny_prime(e)
    p = (1 << e) - 1
    s = 4
    for _ in range(e - 2):
        s = (s * s - 2) % p
    assert s == 0
    return p


def G(z, a):
    """-log(1-za)/z without cancellation for calibration primes."""
    if a > D("1e-12"):
        return -(1 - z * a).ln() / z
    out = term = a
    j = 1
    while True:
        j += 1
        term *= z * a
        nxt = out + term / j
        if nxt == out:
            return out
        out = nxt


def linear(rows):
    a = [list(row) for row in rows]
    n = len(a)
    for i in range(n):
        best = max(range(i, n), key=lambda j: abs(a[j][i]))
        a[i], a[best] = a[best], a[i]
        a[i] = [v / a[i][i] for v in a[i]]
        for j in range(n):
            if i != j:
                a[j] = [u - a[j][i]*v for u, v in zip(a[j], a[i])]
    return [row[-1] for row in a]


def real_branch(base, N, m, nodes):
    with localcontext() as ctx:
        ctx.prec = 130
        cur = list(map(D, base))
        coeff = [D(0)] * m
        fixed = [sum(G(z, D(1)/p**2) for p in base) for z in nodes]
        for _ in range(18):
            y = cur + [N - sum(cur)]
            rows = []
            for z, old in zip(nodes, fixed):
                resid = (sum(G(z, D(1) / p**2) for p in y) - old
                         - sum(v * z**j for j, v in enumerate(coeff)))
                ds = [D(-2) / (p * (p**2-z)) for p in y]
                rows.append([w - ds[-1] for w in ds[:-1]]
                            + [-z**j for j in range(m)] + [-resid])
            if max(abs(row[-1]) for row in rows) < D("1e-108"):
                assert coeff[-1] > 0
                return y, coeff
            step = linear(rows)
            cur = [p + dp for p, dp in zip(cur, step)]
            coeff = [v + dv for v, dv in zip(coeff, step[len(cur):])]
    raise RuntimeError("Newton failed")


def target_E(z, y):
    return sum(G(z, D(1) / t**2) for t in y)


def actual_E(z, factors):
    return sum(e * G(z, D(1) / p**2) for p, e in factors.items())


def denominator(j, factors):
    return sum(D(-e) / p**(2*j) for p, e in factors.items() if e < 0)


@lru_cache(maxsize=None)
def log_prime(p, precision):
    assert getcontext().prec == precision
    return D(p).ln()


def log_x(factors):
    return sum(e * log_prime(p, getcontext().prec) for p, e in factors.items())


def signed_tail(coeff, es):
    tail = {}
    m = len(coeff)
    for e, j in zip(es, range(m, 0, -1), strict=True):
        p = mersenne(e)
        missing = j * coeff[j-1] - sum(D(h) / r**(2*j) for r, h in tail.items())
        v = round(missing * p**(2*j))
        assert v and (j != m or v > 0)
        tail[p] = v
    return tail


def calibrate(factors, s):
    """Tune log x by L*log P followed by d*log(P^f/Q^e)."""
    e, f = 1279, 2203
    P, Q = mersenne(e), mersenne(f)
    lp, lq = (log_prime(p, getcontext().prec) for p in (P, Q))
    residue = s.ln() - log_x(factors)
    L = round(residue / lp)
    delta = f * lp - e * lq
    assert D("1e-390") < abs(delta) < D("1e-378")
    d = round((residue - L*lp) / delta)
    calibrated = dict(factors)
    calibrated[P], calibrated[Q] = L + f*d, -e*d
    assert abs(log_x(calibrated)-s.ln()) < D("1e-120")
    return calibrated, e, f


def show(x):
    return "0" if x == 0 else format(x, ".14E")


def run_case(name, m, base, N, held, es):
    assert all(map(tiny_prime, base)) and len(set(base)) == len(base)
    k = len(base) + 1
    indices = list(range(1, m+k+1))
    zs = [(D(i)/(m+k))**2 for i in indices]
    nodes = [z for i, z in zip(indices, zs) if i != held]
    y, coeff = real_branch(base, N, m, nodes)
    s = prod(y)
    ref = prod(base) * (N - sum(base))
    assert 0 < s - ref < 1 and abs(sum(y) - N) < D("1e-105")
    if k == 2:
        assert N % 2 == 1 and not tiny_prime(N-2)
        assert N < s < D(N)**2 / 4
    fake = {p: 1 for p in base}
    fake.update(signed_tail(coeff, es))
    factors, e, f = calibrate(fake, s)
    gaps = [actual_E(z, factors) - target_E(z, y) for z in zs]
    measured = max(abs(v) for i, v in zip(indices, gaps) if i != held)
    missed = abs(gaps[held-1])
    assert missed > 1000 * measured
    assert denominator(m, factors) < D("1e-32")
    if m > 1:
        assert denominator(m-1, factors) > D("1e4")
    # Independent full recoding, with extra decimal guard digits.
    with localcontext() as ctx:
        ctx.prec += 110
        real_err = abs(log_x(factors) - s.ln())
        assert real_err < D("1e-115")
        signs = [show(actual_E(z, factors)-target_E(z, y)) for z in zs]
        assert signs == list(map(show, gaps))
    # For the two-addend cases recompute Q at the calibrated rational x itself.
    binary_gaps = None
    if k == 2:
        x = log_x(factors).exp()
        binary_gaps = []
        for z, gap in zip(zs, gaps):
            q = 1 + (2/x - D(N)**2 / x**2)*z + z*z/x**2
            diff = (-(z*actual_E(z, factors))).exp() - q
            assert abs(diff - q*((-z*gap).exp()-1)) < D("1e-100")
            binary_gaps.append(show(diff))
    full = sorted((p, e) for p, e in factors.items())
    repetition = {str(p.bit_length()): str(v) for p, v in full if p not in base}
    assert sorted(map(int, repetition)) == sorted(es + (e, f))
    assert all(mersenne(p.bit_length()) == p for p in factors if p not in base)
    return dict(name=name, k=k, m=m, N=N, seed=list(base),
                target_y=[format(v, ".80f") for v in y],
                target_s=format(s, ".80f"), s_minus_adjacent=show(s-ref),
                polynomial=list(map(show, coeff)), withheld_index=held,
                nodes="z_i=(i/(k+m))^2, 1<=i<=k+m",
                error_log_signs=signs, max_active=show(measured),
                omitted=show(missed), integer_target_binary_H_errors=binary_gaps,
                # Exact finite input: seed product times signed powers of 2**index-1.
                mersenne_signed_powers=repetition,
                abs_log_x_minus_log_s=show(real_err),
                denominator_energies={j: show(denominator(j, factors))
                                      for j in range(1, m+1)})


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    getcontext().prec = 610
    data = [run_case(*case) for case in CASES]
    payload = json.dumps(data, ensure_ascii=False, indent=2) + "\n"
    dest = Path(__file__).with_suffix(".json")
    if args.check:
        assert dest.read_text() == payload
    else:
        dest.write_text(payload)
    for a in data:
        print(a["name"], a["max_active"], a["omitted"],
              a["s_minus_adjacent"], a["denominator_energies"])


if __name__ == "__main__":
    main()
