"""Evaluate fixed scales from half-divisor sums. Check independently by products."""
from hashlib import sha256
from math import expm1, fsum, isclose, isqrt, log, prod
from pathlib import Path
import json
import sys

from check import domain
from decoder import primes


def row(n, ps):
    v, factors = n, []
    for p in ps:
        if p*p > v:
            break
        while v % p == 0:
            v //= p
            factors.append(p)
    if v > 1:
        factors.append(v)
    assert prod(factors) == n
    terms = [(1, 1)]
    for p in factors:
        terms += [(p*d, -c) for d, c in terms if (p*d)**2 <= n]
    twice = sum(c*(1 if d*d == n else 2) for d, c in terms)
    assert twice % 2 == 0
    j = twice//2
    assert (j % 2) == (len(factors) == 1)
    if not j:
        return (0., 0., 0)
    assert len(factors) % 2 == 1
    h = 2*j*j/(1+j*j)
    L = log(n)
    result = []
    for scale in (8, 64):
        signed = fsum(c*(scale**(-log(d)/L) - scale**(log(d)/L-1))
                      for d, c in terms if d*d < n)
        positive = prod(-expm1(-log(scale)*log(p)/L) for p in factors)
        assert isclose(signed, positive, rel_tol=1e-10, abs_tol=5e-12)
        result.append(h*signed/(1-1/scale))
    if len(factors) > 1:
        assert result[1] >= 3*result[0] - 3e-11
    return (*result, int(len(factors) == 1))


def evaluate(w, ps):
    N = w["N"]
    xs = domain(N, w["x_mod_30"])
    values = {}
    for x in xs:
        a, b, p = row(x, ps)
        c, d, q = row(N-x, ps)
        values[x] = a*c, b*d, p*q

    def score(subset):
        a, b, g = (fsum(values[x][j] for x in subset) for j in range(3))
        assert (3*a-b)/2 <= g+1e-7 and g <= a+1e-7
        return dict(T8=round(a, 6), T64=round(b, 6), lower=round((3*a-b)/2, 6),
                    G=int(g))
    return dict(N=N, window=score(xs), deleted_PP=score([x for x in xs if not values[x][2]]),
                bags=[score([r[0] for r in bag["rows"]]) for bag in w["bags"]])


if __name__ == "__main__":
    result = Path(__file__).with_name("scales.json")
    raw = Path(__file__).with_name("checks.json").read_bytes()
    samples = json.loads(raw)["cubes"]
    ps = primes(isqrt(max(w["N"] for w in samples)))
    for n in range(2, 4097):
        row(n, ps)
    data = json.dumps(dict(source=sha256(raw).hexdigest(), row_check=[2, 4096],
                           scores=[evaluate(w, ps) for w in samples]),
                      indent=1, sort_keys=True) + "\n"
    if sys.argv[1:] == ["--write"]:
        result.write_text(data)
    elif sys.argv[1:]:
        raise SystemExit("usage: scales.py [--write]")
    else:
        assert data == result.read_text()
    print(data)
