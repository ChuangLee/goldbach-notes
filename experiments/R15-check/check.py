"""R15 小参数精确核对。从工程根目录运行 tools/run-limited.sh -m 1 python3 -B experiments/R15-check/check.py。"""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, lcm, prod


def square(n):
    return isqrt(n) ** 2 == n


def square_root_part(n):
    return max(r for r in range(1, isqrt(n) + 1) if n % (r * r) == 0)


def tau(n):
    assert n > 0
    return 2 * sum(n % r == 0 for r in range(1, isqrt(n) + 1)) - square(n)


def weight(n):
    return (1, 1j, -1, 0, -1j, 1j, 1)[n % 7]


sf = [False] + [square_root_part(n) == 1 for n in range(1, 385)]


def check_row_pairs():
    rows = {}
    for m in range(2, 49):
        rows[m] = [
            (x, x * (m - x), square_root_part(x * (m - x)),
             sf[x] and sf[m - x], weight(x) * weight(m - x))
            for x in range(1, m)
        ]
    positions = matches = nonlinear = sf_nonlinear = nonreal = 0
    for A, B in product(rows, repeat=2):
        n = gcd(A, B)
        a, b = A // n, B // n
        line_count = haar = sf_count = sf_lines = 0
        compensated = 0j
        factorizations = set()
        for x, qx, z, fx, wx in rows[A]:
            for u, qu, v, fu, wu in rows[B]:
                positions += 1
                on_line = b * x == a * u or b * x == a * (B - u)
                assert (b * b * qx == a * a * qu) == on_line
                if b * b * qx == a * a * qu:
                    compensated += wx * wu.conjugate()
                haar += qx == qu
                if not square(qx * qu):
                    assert not on_line
                    continue
                matches += 1
                delta = (v * A) ** 2 - (z * B) ** 2
                left = v * (2 * x - A) - z * (2 * u - B)
                right = v * (2 * x - A) + z * (2 * u - B)
                assert left * right == delta and (delta == 0) == on_line
                if on_line:
                    line_count += 1
                else:
                    key = (z, v, left)
                    assert key not in factorizations
                    factorizations.add(key)
                    nonlinear += 1
                if fx and fu:
                    assert z == gcd(x, A) and v == gcd(u, B)
                    assert A % 2 == B % 2
                    sf_count += 1
                    sf_lines += on_line
        sf_nonlinear += sf_count - sf_lines
        assert line_count == 2 * (n - 1) - (n % 2 == 0)
        terms = [
            weight(a * j) * weight(a * (n - j))
            * (weight(b * j) * weight(b * (n - j))).conjugate()
            for j in range(1, n)
        ]
        midpoint = terms[n // 2 - 1] if n % 2 == 0 else 0
        assert compensated == 2 * sum(terms) - midpoint
        nonreal += compensated.imag != 0
        if A == B:
            assert haar == 2 * (A - 1) - (A % 2 == 0)
        else:
            assert haar <= 2 * tau(abs(A * A - B * B))
        if (A, B) == (32, 8):
            print(f"(32,8) squarefree raw={sf_count}, diagonal={sf_lines}, Haar={haar}")
        if (A, B) == (35, 35):
            support = sum(usable for _, _, _, usable, _ in rows[A])
            assert sf_count - sf_lines >= 8 and sf_lines == 2 * support
            print(f"(35,35) squarefree S={support}, variance={sf_count}, off-diagonal={sf_count-sf_lines}")
    assert nonreal > 0
    print(f"row pairs={len(rows)**2}, position pairs={positions}, square matches={matches}, "
          f"off-diagonal={nonlinear}, squarefree off-diagonal={sf_nonlinear}, "
          f"nonreal compensated sums={nonreal}")


def check_sign_expectations():
    primes = (2, 3, 5, 7, 11, 13, 17, 19)
    targets = range(2, 21)
    pairs = list(product(targets, repeat=2))
    weights = (("unit", lambda n: 1), ("squarefree", lambda n: int(sf[n])), ("complex", weight))
    for name, w in weights:
        means = Counter()
        moments = Counter()
        for signs in product((-1, 1), repeat=len(primes)):
            f = [0, 1]
            for n in range(2, max(targets)):
                p = next(p for p in primes if n % p == 0)
                f.append(signs[primes.index(p)] * f[n // p])
            C = {m: sum(w(x) * f[x] * w(m - x) * f[m - x] for x in range(1, m))
                 for m in targets}
            means.update(C)
            for A, B in pairs:
                moments[A, B] += C[A] * C[B].conjugate()
        count = 2 ** len(primes)
        for m in targets:
            expected = sum(w(x) * w(m - x) for x in range(1, m) if square(x * (m - x)))
            assert means[m] == count * expected
        for A, B in pairs:
            expected = sum(
                w(x) * w(A - x) * (w(u) * w(B - u)).conjugate()
                for x in range(1, A) for u in range(1, B)
                if square(x * (A - x) * u * (B - u))
            )
            assert moments[A, B] == count * expected
        if name == "squarefree":
            for m in targets:
                usable = [x for x in range(1, m) if sf[x] and sf[m - x]]
                off = sum(square(x * (m - x) * u * (m - u))
                          for x in usable for u in usable if u not in (x, m - x))
                mid = int(m % 2 == 0 and sf[m // 2])
                var_numerator = count * moments[m, m] - means[m] ** 2
                assert var_numerator == count ** 2 * (2 * len(usable) - 2 * mid + off)
    print(f"Rademacher weight choices={len(weights)}, sign configurations={count}, "
          f"ordered moments per weight={len(pairs)}")


def check_square_crt():
    cases = incompatible = noncoprime = 0
    for L, r, s in product(range(2, 81), range(1, 9), range(1, 9)):
        period = lcm(r, s) ** 2
        compatible = L % (gcd(r, s) ** 2) == 0
        residues = [x for x in range(0, period, r * r) if (L - x) % (s * s) == 0]
        assert len(residues) == int(compatible)
        direct = sum(x % (r * r) == (L - x) % (s * s) == 0 for x in range(1, L))
        if compatible:
            assert abs(direct * period - L) <= period
            noncoprime += gcd(r, s) > 1
        else:
            assert direct == 0
            incompatible += 1
        cases += 1
    print(f"square CRT cases={cases}, incompatible={incompatible}, compatible noncoprime={noncoprime}")


def check_label_roots():
    positions = 0
    for m in range(2, 129):
        roots = Counter(x*x % m for x in range(1, m) if gcd(x, m) == 1)
        omega = sum(m % p == 0 and all(p % d for d in range(2, isqrt(p) + 1))
                    for p in range(2, m + 1))
        assert max(roots.values()) <= 2 ** (omega + 1)
        seen = set()
        for x in range(1, m):
            d = gcd(x, m)
            L, u, v = m // d, x // d, (m-x) // d
            r, s = square_root_part(u), square_root_part(v)
            e, h = u // (r*r), v // (s*s)
            root = r * pow(s, -1, L) % L
            assert (e*root*root + h) % L == 0
            key = (d, e, h, root)
            assert key not in seen
            seen.add(key)
            positions += 1
    print(f"label root injection positions={positions}, unit-root moduli=127")


def character(q, n):
    values = {1: (1,), 3: (0, 1, -1), 4: (0, 1, 0, -1), 5: (0, 1, 1j, -1j, -1)}
    return values[q][n % q]


def check_squarefree_twists():
    cases = 0
    for a, b in product(range(1, 7), repeat=2):
        if gcd(a, b) > 1:
            continue
        for n, q in product(range(2, 65), (1, 3, 4, 5)):
            def w(x):
                return sf[x] * character(q, x)

            T = sum(w(a*j) * w(a*(n-j)) * (w(b*j) * w(b*(n-j))).conjugate()
                    for j in range(1, n))
            S = sum(sf[j] and sf[n-j] and gcd(j*(n-j), q*a*b) == 1 for j in range(1, n))
            phase = (character(q, a) * character(q, b).conjugate()) ** 2
            assert T == phase * sf[a*b] * S
            for m in (a*n, b*n):
                V = sum(abs(w(x) * w(m-x))**2 for x in range(1, m))
                assert V == sum(sf[x] and sf[m-x] and gcd(x*(m-x), q) == 1 for x in range(1, m))
            cases += 1
    # q=3, M=4 has only the deterministic midpoint.
    assert [x for x in range(1, 4) if sf[x] and sf[4-x] and gcd(x*(4-x), 3) == 1] == [2]
    assert not any(sf[x] and sf[4-x] and gcd(x*(4-x), 6) == 1 for x in range(1, 4))
    print(f"squarefree character identities={cases}, checked both row energies in every case")


def check_local_factors():
    cases = 0
    for Q in (1, 2, 3, 5, 6, 10, 15, 30):
        moduli = [p if Q % p == 0 else p*p for p in (2, 3, 5)]
        period = prod(moduli)
        allowed = [all(x % m != 0 for m in moduli) for x in range(period)]
        for N in range(period):
            direct = sum(allowed[x] and allowed[(N-x) % period] for x in range(period))
            assert direct == prod(m - len({0, N % m}) for m in moduli)
            cases += 1
    print(f"Euler full-period (Q,N) cases={cases}, max period=900")

    for p in (2, 3, 5, 7):
        t = p*p
        totals = [0, 0, 0]
        strata = {}
        for n in range(t):
            counts = [
                sum(x % p != 0 and (n-x) % p != 0 for x in range(t)),
                sum(x != 0 and (n-x) % t != 0 for x in range(t)),
                sum(x != 0 and (p*n-x) % t != 0 for x in range(t)),
            ]
            for i, count in enumerate(counts):
                totals[i] += count
            order = 0 if n % p else (1 if n else 2)
            ratio_sq = Fraction(counts[0]**2, p*counts[1]*counts[2])
            assert strata.setdefault(order, ratio_sq) == ratio_sq
        avg = [Fraction(c, t*t) for c in totals]
        assert avg == [Fraction(p-1, p)**2, Fraction(t-1, t)**2,
                       1 - Fraction(2, t) + Fraction(1, p**3)]
        if p in (2, 3):
            expected = {2: [0, Fraction(1, 3), Fraction(2, 9)],
                        3: [Fraction(3, 49), Fraction(3, 14), Fraction(3, 16)]}[p]
            assert [strata[i] for i in range(3)] == expected
            print(f"p={p} stratum squared ratios=" + ", ".join(str(strata[i]) for i in range(3)))
        print(f"p={p} averaged numerator/base/dilated=" + ", ".join(map(str, avg)))


if __name__ == "__main__":
    check_row_pairs()
    check_sign_expectations()
    check_square_crt()
    check_label_roots()
    check_squarefree_twists()
    check_local_factors()
