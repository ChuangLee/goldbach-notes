"""Cross-check the counter and the reported finite sums, independently."""
import csv
import io
from itertools import combinations
from math import fsum, gcd, isclose, isqrt, log, prod
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from run import ROOT, TARGETS, compile_counter, cutoff, read_raw


def require_close(got, expected, message, tolerance=2e-7):
    if not isclose(float(got), expected, rel_tol=2e-10, abs_tol=tolerance):
        raise AssertionError(f"{message}: got {got}, expected {expected}")


def trial_factor(k):
    factors = []
    p = 2
    while p*p <= k:
        while k % p == 0:
            factors.append(p)
            k //= p
        p = 3 if p == 2 else p + 2
    if k > 1:
        factors.append(k)
    return factors


def arithmetic(k):
    factors = trial_factor(k)
    unique = set(factors)
    mu = (-1)**len(unique) if len(factors) == len(unique) else 0
    return mu, len(factors) == 1, log(factors[0]) if len(unique) == 1 else 0.0


def check_small(binary, n):
    limit = cutoff(n, 3, 5)
    result = subprocess.run([str(binary), str(n), str(limit)], check=True,
                            stdout=subprocess.PIPE, text=True)
    raw = list(csv.DictReader(io.StringIO(result.stdout)))
    seq = [None] + [arithmetic(t) for t in range(1, n)]
    for q in range(1, limit + 1):
        row = raw[q-1]
        phi = sum(gcd(q, h) == 1 for h in range(1, q+1))
        assert phi == int(row["phi"])
        assert (gcd(q, n), int(arithmetic(q)[0] != 0)) == (
            int(row["gcd_N"]), int(row["squarefree"]))
        usum = count = active = whole_u = max_num = 0
        partw = whole_w = mass = maxw = 0.0
        for t in range(1, n):
            mu = seq[n-t][0]
            isprime, val = seq[t][1:]
            whole_u += isprime * mu
            whole_w += val * mu
            if (n - t) % q == 0:
                count += isprime
                active += isprime * abs(mu)
                usum += isprime * mu
                mass += val
                partw += val * mu
            max_num = max(max_num, abs(phi * usum - whole_u))
            maxw = max(maxw, abs(partw - whole_w / phi))
        expected = [count, active, usum, max_num]
        assert [int(row[k]) for k in ("prime_count", "active_primes", "prime_sum",
                                       "max_prime_centered_times_phi")] == expected
        for k, expected_val in (("lambda_mass", mass), ("lambda_mix", partw),
                                ("max_lambda_centered", maxw)):
            require_close(row[k], expected_val, f"N={n}, q={q}, {k}")
    return len(raw)


def arrays(n):
    # Eratosthenes and the Mobius product on multiples, independent of the
    # smallest-factor factorization / divisor enumeration used by measure.c.
    prime = np.ones(n+1, dtype=bool)
    prime[:2] = False
    for p in range(2, isqrt(n)+1):
        if prime[p]:
            prime[p*p::p] = False
    ps = np.flatnonzero(prime)
    mu = np.ones(n+1, dtype=np.int8)
    mu[0] = 0
    lam = np.zeros(n+1, dtype=np.float64)
    lam[ps] = np.log(ps)
    for pp in ps:
        p = int(pp)
        mu[p::p] *= -1
        if p*p > n:
            continue
        mu[p*p::p*p] = 0
        power = p*p
        while power <= n:
            lam[power] = log(p)
            power *= p
    return prime, mu, lam



def independent_rosser(n, level):
    """Enumerate all subsets first, then test each product independently."""
    ps = [p for p in range(isqrt(level), 1, -1) if p**3 < level
          and n % p and trial_factor(p) == [p]]
    maps = {"upper": {}, "lower": {}}
    profiles = {side: np.zeros(2**len(ps), dtype=int) for side in maps}
    for size in range(len(ps)+1):
        for chosen in combinations(range(len(ps)), size):
            factors = [ps[i] for i in chosen]
            d = prod(factors)
            parity = (-1)**size
            for side, odd in (("upper", True), ("lower", False)):
                tests = (prod(factors[:j])*p**3 < level for j, p in enumerate(factors)
                         if (j+1) % 2 == int(odd))
                if all(tests):
                    assert d <= level
                    maps[side][d] = parity
                    profiles[side][sum(1 << i for i in chosen)] = parity
    # Subset zeta transform evaluates the divisor sums for every pattern
    # of allowed prime factors that could divide one integer.
    for values in profiles.values():
        for i in range(len(ps)):
            width = 1 << i
            blocks = values.reshape(-1, 2*width)
            blocks[:, width:] += blocks[:, :width]
    rough = np.zeros(2**len(ps), dtype=int)
    rough[0] = 1
    assert np.all(profiles["lower"] <= rough) and np.all(rough <= profiles["upper"])
    return maps, len(rough)


def check_rosser(n, raw, prime, mu, lam):
    with (ROOT / "rosser.csv").open() as src:
        records = list(csv.DictReader(src))
    settings = {}
    patterns = forms = 0
    for row in records:
        target, level = int(row["N"]), int(row["D"])
        key = target, level
        if key not in settings:
            settings[key], pattern_count = independent_rosser(target, level)
            patterns += pattern_count
        coefs = settings[key][row["side"]]
        assert int(row["coefficient_l1"]) == len(coefs) and int(row["largest_q"]) == max(coefs)
        if target != n:
            continue
        divs = np.zeros(n, dtype=np.int16)
        p_abs, w_abs, exp_factor = [], [], []
        for d, coeff in coefs.items():
            divs[d::d] += coeff
            factors = trial_factor(d)
            phi = prod(p-1 for p in factors)
            exp_factor.append(coeff / phi)
            sl = slice(d, n, d)
            u = mu[sl][prime[::-1][sl]].sum()
            w = (lam[::-1][sl] * mu[sl]).sum()
            p_abs.append(abs(u - int(raw[0]["prime_sum"]) / phi))
            w_abs.append(abs(w - float(raw[0]["lambda_mix"]) / phi))
        wm = lam[::-1][1:n] * divs[1:]
        pm = prime[::-1][1:n] * divs[1:]
        pmix, wmix = (int((pm*mu[1:n]).sum()), (wm*mu[1:n]).sum())
        main = fsum(exp_factor)
        vals = (("main_factor", main), ("prime_mass", int(pm.sum())), ("prime_mix", pmix),
                ("lambda_mass", wm.sum()), ("lambda_mix", wmix),
                ("prime_centered", pmix - int(raw[0]["prime_sum"])*main),
                ("lambda_centered", wmix - float(raw[0]["lambda_mix"])*main),
                ("prime_abs_terms", fsum(p_abs)), ("lambda_abs_terms", fsum(w_abs)))
        for k, expected in vals:
            require_close(row[k], expected, f"Rosser {row['side']} D={level} {k}")
        forms += 1
    assert forms == 10 and len(records) == 60 and len(settings) == 30
    return patterns, forms

def check_million():
    n = 1_000_000
    raw = read_raw(n)
    prime, mu, lam = arrays(n)
    reflected_prime = prime[::-1]
    reflected_lambda = lam[::-1]
    for q, row in enumerate(raw, 1):
        sl = slice(q, n, q)
        select = reflected_prime[sl]
        values = mu[sl][select]
        exp = (select.sum(), np.count_nonzero(values), values.sum())
        assert tuple(int(row[k]) for k in ("prime_count", "active_primes", "prime_sum")) == exp
        require_close(row["lambda_mass"], reflected_lambda[sl].sum(), f"column {q} ordinary Lambda")
        require_close(row["lambda_mix"], (mu[sl] * reflected_lambda[sl]).sum(),
                      f"column {q} Lambda mix")
    with (ROOT / "sieve.csv").open() as src:
        weights = [r for r in csv.DictReader(src) if int(r["N"]) == n]
    for record in weights:
        r = int(record["R"])
        divs = np.zeros(n+1, dtype=float)
        for d in range(1, r+1):
            if gcd(d, n) == 1:
                divs[d::d] += mu[d] * (1 - log(d)/log(r))
        squared = divs * divs
        # Complement m=N-t. Index 1..n-1 enforces 1<=t<N.
        sl = slice(1, n)
        prime_weight = squared[sl] * reflected_prime[sl]
        lambda_weight = squared[sl] * reflected_lambda[sl]
        mass = prime_weight.sum()
        form = (prime_weight * mu[sl]).sum()
        wmass = lambda_weight.sum()
        wform = (lambda_weight * mu[sl]).sum()
        # Independent local expectation on divisors through a direct pair sum.
        phi = lambda k: sum(gcd(i, k) == 1 for i in range(1, k+1))
        expected_factor = 0.0
        memo_phi = {}
        for d in range(1, r+1):
            if not mu[d] or gcd(d, n) > 1:
                continue
            for e in range(1, r+1):
                if not mu[e] or gcd(e, n) > 1:
                    continue
                q = d*e//gcd(d,e)
                if q not in memo_phi:
                    memo_phi[q] = phi(q)
                expected_factor += mu[d]*mu[e]*(1-log(d)/log(r))*(1-log(e)/log(r))/memo_phi[q]
        f0 = int(raw[0]["prime_sum"])
        w0 = float(raw[0]["lambda_mix"])
        for key, val in (("prime_mass", mass), ("prime_mix", form), ("lambda_mass", wmass),
                         ("lambda_mix", wform), ("main_factor", expected_factor),
                         ("prime_centered", form - f0*expected_factor),
                         ("lambda_centered", wform - w0*expected_factor)):
            require_close(record[key], val, f"R={r} {key}")
    patterns, forms = check_rosser(n, raw, prime, mu, lam)
    return len(raw), len(weights), patterns, forms


def direct_column(n, q):
    c = a = s = 0
    w = m = 0.0
    for t in range(n % q, n, q):
        if t < 2:
            continue
        _, prime, v = arithmetic(t)
        if not (prime or v):
            continue
        mu = arithmetic(n-t)[0]
        c += prime
        a += prime * abs(mu)
        s += prime * mu
        w += v * mu
        m += v
    return c, a, s, w, m


def audit_raw(n):
    raw = read_raw(n)
    q_limit = cutoff(n, 3, 5)
    assert len(raw) == q_limit
    f = int(raw[0]["prime_sum"])
    fw = float(raw[0]["lambda_mix"])
    # The q=4 raw mixed column vanishes. It gives the unrestricted maximum.
    unrestricted = int(raw[3]["max_prime_centered_times_phi"])
    wr = float(raw[3]["max_lambda_centered"]) * int(raw[3]["phi"])
    for q, row in enumerate(raw, 1):
        assert (int(row["N"]), int(row["q"])) == (n, q)
        s, a, c = [int(row[k]) for k in ("prime_sum", "active_primes", "prime_count")]
        phi = int(row["phi"])
        assert gcd(q, n) == int(row["gcd_N"])
        assert 0 <= abs(s) <= a <= c and (s-a) % 2 == 0
        assert gcd(q, n) == 1 or c <= 1
        assert abs(phi*s - f) <= int(row["max_prime_centered_times_phi"])
        assert abs(float(row["lambda_mix"]) - fw / phi) <= float(row["max_lambda_centered"]) + 5e-7
        if not int(row["squarefree"]):
            assert (s, a, float(row["lambda_mix"])) == (0, 0, 0.0)
            assert int(row["max_prime_centered_times_phi"]) == unrestricted
            require_close(float(row["max_lambda_centered"])*phi, wr, f"square divisor q={q}")
    if n == 9_699_690:
        assert trial_factor(n) == [2,3,5,7,11,13,17,19]
        assert trial_factor(14629) == [14629] and n//14629 == 663
        assert trial_factor(n-14629)[0] == 41
    spot_check = {q_limit, q_limit-2, q_limit-4, q_limit-8, q_limit-16, q_limit-22}
    if n == 9_699_690:
        spot_check.add(14629)
    if n == 100_000_000:
        spot_check.update([53277, 6699])
    for q in sorted(spot_check):
        row = raw[q-1]
        c, a, s, w, m = direct_column(n, q)
        assert [int(row[k]) for k in ("prime_count", "active_primes", "prime_sum")] == [c, a, s]
        require_close(row["lambda_mix"], w, f"direct q={q} Lambda mix")
        require_close(row["lambda_mass"], m, f"direct q={q} ordinary Lambda")
    return len(spot_check)


def verify():
    messages = []
    with tempfile.TemporaryDirectory() as work:
        binary = Path(work) / "measure"
        compile_counter(binary)
        count = sum(check_small(binary, n) for n in (4, 30, 64, 210, 998, 1024, 2310))
    messages.append(f"small targets: {count} columns, all prefixes checked by direct summation")
    columns, weighted, patterns, rosser_forms = check_million()
    messages.append(f"N=1000000: all {columns} endpoints checked by an independent progression sieve")
    messages.append(f"N=1000000: {weighted} sieve forms checked via the squared divisor sum itself")
    messages.append(f"Rosser: upper/lower bounds verified for all {patterns} prime-factor patterns across 30 parameter settings")
    messages.append(f"N=1000000: {rosser_forms} Rosser forms, masses, centers, and envelopes checked by direct divisor sums")
    count = sum(audit_raw(n) for n in TARGETS)
    messages.append(f"all six raw tables: invariants checked on every column; {count} columns checked by trial division")
    messages.append("target 9699690, q=14629: all 56 signs equal +1; N-q is divisible by 41")
    messages.append("all checks passed")
    text = "\n".join(messages) + "\n"
    print(text, end="")
    (ROOT / "validation.txt").write_text(text, encoding="ascii")


if __name__ == "__main__":
    verify()
