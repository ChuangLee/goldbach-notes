"""Finite CRT comparisons for R64. Run --check on either host without FFTs."""
from fractions import Fraction as F
import argparse
from collections import Counter
from itertools import product
import json
import math
from pathlib import Path
import subprocess
import tempfile

from big import HERE, S, check, load


def dickman(s):
    """Expand rho(n - t) at t=0 from the preceding segment."""
    a = [F(1)] + [F(0)]*80
    for n in range(2, math.ceil(s)+1):
        b = [F(0)]
        for j in range(len(a)-1):
            b.append((a[j] + j*b[j]) / (n*(j+1)))
        b[0] = a[0]-sum(b)
        a = b
    u = F(math.ceil(s)) - F(str(s))
    return float(sum(c*u**j for j, c in enumerate(a)))


def exact(primes, H):
    """Enumerate W,U, and independently compare both difference kernels."""
    Q = math.prod(primes)
    unit = [int(math.gcd(i, Q) == 1) for i in range(Q)]
    A = [i for i in range(2, H+1) if unit[i % Q]]
    n = len(A)
    P = F(sum(unit), Q)
    right = both = F(0)
    for w in range(0, Q, 2):
        pair = [unit[i]*unit[(w-i) % Q] for i in range(Q)]
        a = F(sum(pair), Q)
        m1, m2 = n*a/P, H*a
        t = sum(unit[(w-i) % Q] for i in A)
        right += (t-m1)**2/m1
        # The mean of T over U equals m2 for this w.
        ts = [sum(pair[(u+i) % Q] for i in range(1, H+1)) for u in range(Q)]
        both += F(sum(t*t for t in ts), Q)/m2 - m2
    right /= Q//2
    both /= Q//2
    r1 = {p: F(p-1, p*(p-2)) for p in primes if p != 2}
    r2 = {p: F(2*p-1, p*(p-1)) for p in primes if p != 2}
    def K(h, rates):
        return math.prod((1-r for p, r in rates.items() if h % p), start=F(1))
    v1 = sum(K(i-j, r1) for i in A for j in A)/n - 2*P*n
    v2 = 1 + F(2, H)*sum((H-h)*K(h, r2) for h in range(2, H, 2)) - 2*H*P**2
    # Independent random-modulus expansion. Units modulo 1 form one class.
    ap = buckets = F(0)
    for bits in product((False, True), repeat=len(r1)):
        chosen = [p for p, bit in zip(r1, bits) if bit]
        d = math.prod(chosen)
        phi = math.prod(p-1 for p in chosen)
        counts = Counter(i % d for i in A)
        def probability(rates):
            return math.prod(r if p in chosen else 1-r for p, r in rates.items())
        ap += probability(r1)*(F(sum(c*c for c in counts.values()), n) - F(n, phi))
        tail = H % (2*d)
        buckets += probability(r2)*F(tail*(2*d-tail), 2*d*H)
    if (v1, v2) != (right, both) or (ap, buckets) != (right, both):
        raise ValueError((Q, H, v1, v2, right, both, ap, buckets))
    return dict(Q=Q, H=H, A=n, right=str(right), both=str(both))


def small():
    return [exact(primes, h) for primes in ((2, 3, 5), (2, 3, 5, 7))
            for h in (11, 29, 60)]


def compare(rows):
    rough = load("rough-big.json")
    out = {"exact": small(), "points": [], "rho": {str(s): dickman(s) for s in S}}
    for r in rows:
        b, s = r["b"], float(r["s"])
        if r["H"] != 3*(1 << (b-2)):
            raise ValueError("midpoint mismatch")
        D = rough[str(b)][str(s)]["D"]
        out["points"].append(dict(b=b, s=s, H=r["H"], A=r["A"], D=D,
                                  D_over_rho=round(D/dickman(s), 8),
                                  right=round(r["right"], 7), both=round(r["both"], 7),
                                  max_roundoff=r["max_roundoff"]))
    # The same set of sieving primes is used throughout this interval.
    out["plateau"] = [{"s": s, "z": (1.5*2**27)**(1/s), "rho": dickman(s),
                       "D": rough["27"]["4.0"]["D"]} for s in (3.95, 4., 4.04)]
    if not all(113 < r["z"] < 127 for r in out["plateau"]):
        raise ValueError("different sieve")
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="verify the stored results without compiling")
    args = parser.parse_args()
    if args.check:
        old = load("shift.json")
        keys = [(r["b"], r["s"]) for r in old["points"]]
        if keys != list(product((23, 25, 27, 29), S)):
            raise ValueError("incomplete grid")
        if old != compare(old["points"]):
            raise ValueError("changed reference values")
        check(dickman(2), 1-math.log(2), 14)
        print(len(old["exact"]), "exact checks,", len(old["points"]), "stored comparisons")
        return
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "r64"
        subprocess.run(["/usr/bin/clang++", "-std=c++17", "-O3", "-Wall", "-Wextra",
                        HERE / "big.cpp", "-framework", "Accelerate", "-o", exe], check=True)
        rows = [json.loads(subprocess.check_output([exe, str(b), str(b), str(s), "--shift"]))
                for b in (23, 25, 27, 29) for s in S]
    (HERE / "shift.json").write_text(json.dumps(compare(rows), indent=1, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
