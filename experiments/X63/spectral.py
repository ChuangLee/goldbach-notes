"""Exact CRT fibre kernels and finite residue-graph controls. Python 3.9+."""
from fractions import Fraction as F
from functools import lru_cache
from collections import Counter, defaultdict
from math import gcd, prod, factorial
import json


@lru_cache(None)
def pf(x):
    return tuple(p for p in range(2, x + 1)
                 if x % p == 0 and all(p % d for d in range(2, int(p ** .5) + 1)))


def divisors_square_free(primes):
    z = [(1, 1, 1)]
    for p in primes:
        z += [(e * p, -mu, phi * (p - 1)) for e, mu, phi in z]
    return z


def ram(e, x):
    return prod((p - 1 if x % p == 0 else -1) for p in pf(e))


def local(x, t, sign):
    f = factorial(t)
    pairs = Counter((gcd(v, f), gcd(x + sign * v, f))
                    for v in range(x * f) if gcd(x, v) == 1)
    rows, cols = Counter(), Counter()
    m = sum(pairs.values())
    for (r, c), n in pairs.items():
        rows[r] += n
        cols[c] += n
    assert rows == cols
    modes = divisors_square_free([p for p in pf(f) if x % p])
    for e, _, ph in modes:
        for a, _, _ in modes:
            assert sum(n * ram(e, r) * ram(a, r) for r, n in rows.items()) == (m * ph if e == a else 0)
    nontrivial = errors = nbound = 0
    for r in rows:
        for c in cols:
            v = sum(F(mu * ram(e, r) * ram(e, c), ph * ph) for e, mu, ph in modes)
            assert pairs[r, c] * m == rows[r] * cols[c] * v
            nontrivial += v != 1
            errors += int(v == 0)
    # Distinct exact sign labels, same basis and sharp spectral norm after centering.
    for seed in range(5):
        a = {r: (-1) ** ((r * 17 + seed) % 7) for r in rows}
        b = {r: (-1) ** ((r * 29 + 3 * seed) % 11) for r in rows}
        full = F(sum(n * a[r] * b[c] for (r, c), n in pairs.items()), m)
        for lim in (1, 2, 3, 6, 10, 31):
            short, tail = F(0), F(0)
            for e, mu, ph in modes:
                if e > lim:
                    tail = max(tail, F(1, ph))
                else:
                    z = [sum(n * g[r] * ram(e, r) for r, n in rows.items()) for g in (a, b)]
                    short += F(mu * z[0] * z[1], m * m * ph * ph)
            assert abs(full - short) <= tail
            nbound += 1
    return (m, len(rows) ** 2, nontrivial, errors, len(modes) ** 2, nbound)


def small_table(center, t, primes):
    m = center * factorial(t)
    primes = [p for p in primes if m % p]
    def residual(x):
        for p in primes:
            while x % p == 0:
                x //= p
        return x
    r = {x: residual(x) for x in range(1, center)}
    n = len(r)
    f = Counter((gcd(x, m), gcd(center - x, m)) for x in r)
    true = Counter((r[x], r[center - x]) for x in r)
    dist = defaultdict(Counter)
    for x, v in r.items():
        assert gcd(x, m) == gcd(v, m)
        dist[gcd(x, m)][v] += 1
    rows = {k: sum(z.values()) for k, z in dist.items()}
    # Exact joint law of the gcd classes, independent conditional samples.
    overlap = F(0)
    miss = F(0)
    for (a, b), count in true.items():
        i, j = gcd(a, m), gcd(b, m)
        q = F(f[i, j] * dist[i][a] * dist[j][b], rows[i] * rows[j] * n)
        overlap += min(F(count, n), q)
        miss += q
    def discrepancy(g, h):
        mg = {k:F(sum(g(x) * z for x, z in c.items()), rows[k]) for k,c in dist.items()}
        mh = {k:F(sum(h(x) * z for x, z in c.items()), rows[k]) for k,c in dist.items()}
        a = sum(g(x) * h(y) * z for (x, y), z in true.items())
        b = sum(mg[i] * mh[j] * z for (i, j), z in f.items())
        return F(a - b, n)
    assert discrepancy(lambda x:gcd(x, m), lambda y:gcd(y, m)) == 0
    chi = lambda x: (0,1,0,-1)[x % 4]
    same = discrepancy(chi, chi)
    signed = F(sum(chi(x)*chi(y)*cnt for (x,y),cnt in true.items()),n)
    if all(p%4 == 1 for p in primes):
        assert signed == F(-center//2,n)
    # The first rectangle recognizes the genuine prime rows in a fixed interior window.
    lo = center // 3
    def large_prime(x):
        return int(lo <= x <= center - lo and x >= 2 and all(x % i for i in range(2, int(x**.5)+1)))
    actual = sum(large_prime(x)*large_prime(center-x) for x in r)
    recovered = sum(large_prime(x)*large_prime(y)*z for (x,y),z in true.items())
    assert actual == recovered
    return {"N":center,"D_primes":primes,"observed_pairs":len(true),
            "positive_pp_rows":actual,"prime_rectangle":str(discrepancy(large_prime,large_prime)),
            "signed_chi4":str(same),"raw_chi4":str(signed),"projected_chi4":str(signed-same),"TV":str(1-overlap),
            "reference_mass_on_actual_support":str(miss)}


def main():
    tests = [local(x,t,sg) for x in range(1,21) for t in range(2,7) for sg in (-1,1)]
    data = {k:sum(z[i] for z in tests) for i,k in enumerate(
        ("crt_samples","kernel_cells","nontrivial_cells","impossible_cells","orthogonality","tail_bounds"))}
    data["fibres"] = len(tests)
    data["controls"] = [small_table(n, 5, p) for n in (2048, 9240, 15016, 5912, 12032)
                      for p in ((13,17,29,37), (7,11,13,17,19,23,29,31))]
    # The exact -1/2 bound for the *centred* finite statistic already fails at N=9240.
    data["first_fixed_half_failure"] = next(a["N"] for a in data["controls"][::2]
                                             if F(a["signed_chi4"]) > F(-1,2))
    assert data["first_fixed_half_failure"] == 9240
    for item in data["controls"][::2]:
        assert abs(F(item["projected_chi4"])) < F(1,100)
    print(json.dumps(data, sort_keys=True, indent=2))


if __name__=="__main__":
    main()
