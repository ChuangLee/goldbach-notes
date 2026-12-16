"""Two fixed squarefree product panels, no fitting. Standard library only."""
from __future__ import annotations

import argparse
import bisect
import hashlib
import json
import math
from collections import Counter
from fractions import Fraction
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "X102"))
from scale_check import prime


def digest(*args):
    return hashlib.sha256("|".join(map(str, args)).encode("ascii")).hexdigest()


def signs(p):
    assert p % 3 and p % 5
    return (1 if p % 3 == 1 else -1, 1 if p % 5 in (1, 4) else -1)


def sieve(n):
    m = bytearray(b"\1") * (n + 1)
    m[:2] = b"\0\0"
    for j in range(2, math.isqrt(n) + 1):
        if m[j]:
            m[j*j::j] = bytes((n-j*j)//j+1)
    return [i for i in range(2, n+1) if m[i]]


def three(y, primes):
    if y % 3 == 0 or y % 5 == 0 or prime(y):
        return ()
    # The smallest of three factors cannot exceed the cube root.
    for a in primes:
        if a**3 > y:
            return ()
        if y % a:
            continue
        t = y//a
        if t % a == 0 or prime(t):
            return ()
        for j in range(bisect.bisect_right(primes, a), len(primes)):
            b = primes[j]
            if b*b >= t:
                return ()
            if not t % b:
                return (a, b, t//b) if prime(t//b) else ()
        raise RuntimeError("sieve is too short")
    raise RuntimeError("small-factor table is too short")


def addresses(j, i, primes):
    n = 1 << j
    P = Fraction(4, 3)**i
    first = [q for q in primes if P < q <= P*4/3]
    assert first and all(n**.13 < q < n**.15 for q in first)

    def choices(lo, hi, key):
        domain = primes[bisect.bisect_right(primes, n**lo):bisect.bisect_left(primes, n**hi)]
        return sorted(domain, key=lambda q: digest(j, key, q))

    # Pick coprime columns before reading any reflected integer.
    second = choices(.20, .22, "second")[:18]
    third = choices(.25, .27, "third")[:16]
    rows = []
    for u in second:
        for v in third:
            lo = max(math.ceil(Fraction(36*n, 100) / (P*u*v)), math.ceil(n**.36))
            hi = min(math.floor(Fraction(45*n, 100) / (P*u*v)), math.floor(n**.44))
            if lo > hi:
                continue
            left = bisect.bisect_left(primes, lo)
            right = bisect.bisect_right(primes, hi)
            if right > left:
                w = primes[left + int(digest("cofactor", j, u, v), 16) % (right-left)]
                rows.append((u, v, w))
    assert len(rows) > 100 and n**.44 < primes[-1]
    return first, rows


def report(j, i, primes):
    n = 1 << j
    first, rows = addresses(j, i, primes)
    cells, witnesses, coordinates = [], [], []
    for u, v, w in rows:
        b = u*v*w
        s = 1 if int(digest("row", b), 16) % 2 else -1
        for p in first:
            x = p*b
            y = n-x
            assert 3*x >= n and 3*x <= 2*n and y % p
            coordinates.append((x, p, u, v, w, s, signs(u)[0]))
            factors = three(y, primes)
            if factors:
                assert math.prod(factors) == y and len(set(factors)) == 3
                assert all(q > 5 and prime(q) for q in factors)
                if len(witnesses) < 3:
                    witnesses.append([x, y, list(factors)])
            cells.append((x, b, int(bool(factors))))
    assert len(set(x for x, _, _ in cells)) == len(cells)
    # Predict on the three symbol laws before inspecting the true y labels.
    synthetic = {}
    for tag, which in [("b", 5), ("p2_mod3", 6), ("one", None)]:
        a = [t[which] if which is not None else 1 for t in coordinates]
        synthetic[tag] = {
            "absolute_row_total": sum(abs(sum(a[k:k+len(first)])) for k in range(0, len(a), len(first))),
            "smooth": sum(a),
            "twist_p2_mod3": sum(x*t[6] for x, t in zip(a, coordinates)),
        }
    assert all(s["absolute_row_total"] == len(cells) for s in synthetic.values())
    assert synthetic["one"]["smooth"] == synthetic["p2_mod3"]["twist_p2_mod3"] == len(cells)

    def read(label):
        return dict(count=sum(label), row_loads=sorted(Counter(
            sum(label[k:k+len(first)]) for k in range(0, len(label), len(first))).items()),
            divisible=[sum(a for a, (x,b,_) in zip(label, cells) if (n-x) % t == 0) for t in [3, 5]],
            twists=[sum(a*signs(x)[t] for a, (x,b,_) in zip(label, cells)) for t in range(2)])

    def control(mod):
        # Group before changing labels. Two characters can leave more than one residue.
        out = [a for x, b, a in cells]
        groups = {}
        for k,(x, b, a) in enumerate(cells):
            key = signs(x) if mod == "chars" else (n-x) % mod
            groups.setdefault((b, key), []).append(k)
        for group in groups.values():
            perm = sorted(group, key=lambda t: digest("control", j, mod, cells[t][0]))
            for dest, src in zip(group, perm):
                out[dest] = cells[src][2]
        assert all(sum(out[t] - cells[t][2] for t in g) == 0 for g in groups.values())
        return out

    true = [a for x,b,a in cells]
    results = {"actual":read(true)}
    for mod in [1, 3, "chars", 15]:
        perm = control(mod)
        results["within_b_mod"+str(mod)] = dict(**read(perm), moved=sum(a != b for a,b in zip(true,perm)))
    assert results["actual"]["count"] > 0
    for a in results.values():
        assert a["row_loads"] == results["actual"]["row_loads"]
    assert results["actual"]["divisible"] == [0, 0]
    assert results["within_b_mod3"]["twists"][0] == results["actual"]["twists"][0]
    assert results["within_b_modchars"]["twists"] == results["actual"]["twists"]
    assert results["within_b_mod15"]["twists"] == results["actual"]["twists"]
    return dict(N=n, slope=i, p1=first, rows=len(rows), cells=len(cells),
                panel_sha256=digest(*coordinates), inputs=coordinates[:2], signs=synthetic,
                probes=results, positive=witnesses)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    primes = sieve(1 << 21)
    runs = {"design":report(42, 14, primes), "holdout":report(44, 14, primes)}
    out = json.dumps(runs, indent=2) + "\n"
    if args.check:
        assert (HERE/"trial.json").read_text() == out
        print("ok", [(d["N"],d["cells"],d["probes"]["actual"]["count"]) for d in runs.values()])
    else:
        print(out, end="")


if __name__ == "__main__":
    main()
