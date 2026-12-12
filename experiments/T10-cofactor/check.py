"""Independent finite checks. Run with Python 3, NumPy and PARI/GP."""
import ast
import csv
import json
import math
import subprocess
from collections import Counter
from functools import lru_cache
from pathlib import Path

import numpy as np


OUT = Path(__file__).resolve().parent


@lru_cache(maxsize=40000)
def factors(n):
    rest = n
    ans = []
    p = 2
    while p*p <= rest:
        if rest % p == 0:
            e = 0
            while rest % p == 0:
                e += 1
                rest //= p
            ans.append((p, e))
        p += 1 if p == 2 else 2
    if rest > 1:
        ans.append((rest, 1))
    return ans


def mu(n):
    f = factors(n)
    return 0 if any(e > 1 for _, e in f) else (-1)**len(f)


def lam(n):
    return (-1)**sum(e for _, e in factors(n))


def jacobi(a, n):
    assert n > 0 and n % 2
    a %= n
    s = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                s = -s
        if a % 4 == n % 4 == 3:
            s = -s
        a, n = n % a, a
    return s if n == 1 else 0


def gp(program):
    run = subprocess.run(["gp", "-fq"], input=program, text=True,
                         capture_output=True, check=True)
    if run.stderr:
        raise RuntimeError(run.stderr)
    return [ast.literal_eval(line) for line in run.stdout.splitlines()]


def perm_sign(images):
    assert sorted(images) == list(range(len(images)))
    seen = set()
    sign = 1
    for start in range(len(images)):
        if start in seen:
            continue
        i = images[start]
        seen.add(start)
        while i not in seen:
            sign *= -1
            seen.add(i)
            i = images[i]
    return sign


def finite_actions():
    tests = Counter()
    for u in range(1, 2001):
        perm = []
        for _, e in factors(u):
            start = len(perm)
            perm.extend(range(start+1, start+e+1))
            perm.append(start)
        assert perm_sign(perm) == lam(u)
        tests["chain_permutations"] += 1
        if u % 2 == 0:
            continue
        units = [a for a in range(u) if math.gcd(a, u) == 1]
        for g in (2, 5, 7):
            if math.gcd(u, g) > 1:
                continue
            assert perm_sign([g*i % u for i in range(u)]) == jacobi(g, u)
            tests["zolotarev"] += 1
        if u > 1:
            inv = [pow(a, -1, u) for a in units]
            size2 = sum(x == a for a, x in zip(units, inv))
            assert size2 == 2**len(factors(u))
            assert len({a*a % u for a in units}) * size2 == len(units)
            assert perm_sign([units.index(i) for i in inv]) == (-1)**((len(units)-size2)//2)
            tests["unit_inversion_and_square_kernel"] += 1
    # Fixed-conductor power maps need not be permutations of odd-order residue rings.
    for p in (5, 7, 11, 13, 17, 19, 23):
        assert len({i*i % p for i in range(p)}) < p
    for p in (2, 3, 5, 7):
        def delta(k):
            return (k-k**p)//p
        for h in (3, 9):
            for u in (*range(1, 5001), *range(9999991, 10000001)):
                correction = (u**p + (-h)**p - (u-h)**p)//p
                assert delta(u-h) == delta(u) + delta(-h) + correction
                tests["buium_updates"] += 1
    return dict(tests)


def rank_mod(values, prime):
    a = np.array(values, dtype=np.int64) % prime
    rank = 0
    for col in range(a.shape[1]):
        pivots = np.flatnonzero(a[rank:, col])
        if not len(pivots):
            continue
        row = rank + int(pivots[0])
        a[[rank, row]] = a[[row, rank]]
        mult = a[rank+1:, col] * pow(int(a[rank, col]), -1, prime) % prime
        a[rank+1:] = (a[rank+1:] - mult[:, None]*a[rank]) % prime
        rank += 1
        if rank == len(a):
            break
    return rank


def redei(u):
    # Transpose of Stevenhagen (16); include the ramified prime 2.
    signed = [((-1)**((p-1)//2)*p, p) for p, _ in factors(u)]
    if u % 4 == 1:
        signed.append((-4, 2))
    t = len(signed)
    matrix = np.zeros((t, t), dtype=int)
    for i, (_, p) in enumerate(signed):
        for j, (disc, _) in enumerate(signed):
            if i != j:
                symbol = (1 if disc % 8 in (1, 7) else -1) if p == 2 else jacobi(disc, p)
                matrix[i, j] = int(symbol < 0)
        matrix[i, i] = sum(matrix[i]) % 2
    return t-1-rank_mod(matrix, 2)


def r3_coefficients(bound):
    theta = np.zeros(bound+1, dtype=np.int64)
    theta[0] = 1
    squares = [i*i for i in range(1, math.isqrt(bound)+1)]
    theta[squares] = 2
    power = theta
    for _ in range(2):
        result = power.copy()
        for sq in squares:
            result[sq:] += 2*power[:-sq]
        power = result
    assert np.count_nonzero(theta[1:]) == math.isqrt(bound)
    return power


def mock_coefficients(bound):
    # Chen--Garvan (1.7), first expansion, over Z/4Z.
    series = np.zeros(bound+1, dtype=int)
    for k in range(math.isqrt(bound)):
        term = np.zeros_like(series)
        term[(k+1)**2] = 1
        for j in range(k):
            a = 2*j+1
            term[a:] = (term[a:] + term[:-a]) % 4
        for j in range(k+1):
            a = 2*j+1
            for _ in range(2):
                for i in range(a, bound+1):
                    term[i] = (term[i] + term[i-a]) % 4
        series = (series + term) % 4
    return series


def classes_and_theta():
    bound = 12000
    small = [u for u in range(1, bound+1, 2) if mu(u)]
    # Fixed deterministic sample near 10^7 and all four lines of Milovic's Thm 1.
    large = [u for u in range(9999001, 10**7, 18) if mu(u)]
    milovic = []
    for c in range(2, 34, 2):
        for a in range(1, 1000, 2):
            u = a*a + c**4
            if u > 10**7 or factors(u) != [(u, 1)]:
                continue
            cases = {(0, 1): 0, (0, 7): 8, (2, 3): 0, (2, 5): 8}
            residue = min(a % 16, -a % 16)
            if (c % 4, residue) in cases:
                milovic.append((u, c % 4, residue, cases[c % 4, residue]))
    values = sorted(set(small + large + [u for u, *_ in milovic]))
    program = ("f(u)={my(C=quadclassunit(quaddisc(-u))); print([u,C.no,C.cyc])};\n"
               + "".join(f"f({u})\n" for u in values))
    groups = {u: (h, cyclic) for u, h, cyclic in gp(program)}
    assert len(groups) == len(values)
    r3 = r3_coefficients(bound)
    counts, classes16 = Counter(), Counter()
    examples = []
    collisions = {}
    witness = None
    for u, (h, cyclic) in groups.items():
        rank2 = sum(x % 2 == 0 for x in cyclic)
        rank4 = sum(x % 4 == 0 for x in cyclic)
        assert math.prod(cyclic) == h
        assert rank2 == len(factors(u)) - int(u % 4 == 3)
        assert rank4 == redei(u)
        counts["pari_genus_and_redei"] += 1
        if u <= bound and u > 3:
            predicted = {1: 12*h, 3: 24*h, 5: 12*h, 7: 0}[u % 8]
            assert r3[u] == predicted
            counts["r3_fundamental"] += 1
            if u % 8 == 3:
                assert (r3[u] % 16 == 8) == (factors(u) == [(u, 1)])
                counts["theta_prime_branch"] += 1
        if 3 < u <= 800 and u % 4 == 3:
            assert sum(a*jacobi(a, u) for a in range(1, u+1)) == -u*h
            counts["class_number_jacobi"] += 1
        if u > 3 and u % 3 and u <= bound:
            key = (u % 72, h % 16)
            if key in collisions and collisions[key][1] != mu(u) and witness is None:
                witness = (collisions[key][0], u, key, groups[collisions[key][0]][0], h)
            collisions[key] = (u, mu(u))
        if u > 2 and factors(u) == [(u, 1)]:
            assert (h % 4 == 0) == (u % 8 == 1)
            represented = any(math.isqrt(u-32*y*y)**2 == u-32*y*y
                              for y in range(math.isqrt(u//32)+1))
            assert (h % 8 == 0) == represented
            counts["prime_h_mod4_mod8"] += 1
            if u % 8 == 1:
                z = 2
                while jacobi(z, u) == 1:
                    z += 1
                root = pow(z, (u-1)//4, u)
                assert root*root % u == u-1
                redei_symbol = jacobi(1+root, u)
                assert redei_symbol == jacobi(1-root, u)
                assert (redei_symbol == 1) == (h % 8 == 0)
                counts["redei_minus1_2_p"] += 1
    for u, c, residue, expected in milovic:
        assert groups[u][0] % 16 == expected
        classes16[f"c={c},abs(a)={residue}"] += 1
        if classes16[f"c={c},abs(a)={residue}"] == 1:
            examples.append([u, groups[u][0], c, residue])

    # Exact rational H is multiplied by 6 to cover exceptional stabilizers.
    hurwitz = gp("for(n=1,4096, print([n,6*qfbhclassno(n),6*qfbhclassno(4*n)]))\n")
    for n, h6, h4_6 in hurwitz:
        assert r3[n] == 2*(h4_6-2*h6)
    counts["gauss_all_indices"] = len(hurwitz)
    h6_table = [0] + [row[1] for row in hurwitz]
    for ell in (3, 5, 7):
        for m in range(1, len(h6_table)//(ell*ell)):
            lower = h6_table[m//(ell*ell)] if m % (ell*ell) == 0 else 0
            hecke = h6_table[m*ell*ell] + jacobi(-m, ell)*h6_table[m] + ell*lower
            assert hecke == (ell+1)*h6_table[m]
            counts["hurwitz_hecke"] += 1
    series = mock_coefficients(400)
    impostors = []
    for k in range(1, len(series)):
        u = 8*k-1
        h6 = hurwitz[u-1][1]
        assert h6 % 6 == 0 and series[k] == (-1)**(k+1)*(h6//6) % 4
        f = factors(u)
        odds = [(p, e) for p, e in f if e % 2]
        odd_test = len(odds) == 1 and odds[0][1] % 4 == 1
        two_test = (len(odds) == 2 and all(e % 4 == 1 for _, e in odds)
                    and jacobi(odds[0][0], odds[1][0]) == -1)
        assert (series[k] % 2 != 0) == odd_test
        assert (series[k] == 2) == two_test
        if odd_test and f != [(u, 1)]:
            impostors.append(u)
    counts["mock_coefficients"] = len(series)-1
    large_mock = gp("forstep(u=9999007,9999999,8,print([u,qfbhclassno(u)]))\n")
    for u, h in large_mock:
        odds = [(p, e) for p, e in factors(u) if e % 2]
        assert h % 2 == int(len(odds) == 1 and odds[0][1] % 4 == 1)
    counts["near_limit_hurwitz_parity"] = len(large_mock)
    assert gp("print([qfbhclassno(19),qfbhclassno(19*17^2)])\n") == [[1, 17]]
    assert r3[19] == 24 and r3[19*17**2] == 408
    return dict(counts=counts, near_limit=len(large), four_mod16_cases=classes16,
                mod16_examples=examples, first_collision=witness,
                mock_false_primes=len(impostors), first_coprime6_mock_impostor=next(
                    u for u in impostors if math.gcd(u, 6) == 1))


def clock_checks():
    # Directly rotate residues as n advances by nine; no factor calls in updates.
    targets = [n for n in range(4, 501, 2) if n % 3]
    checks = Counter()
    for N in targets:
        b = [0] + [math.prod({1: -2, 2: 1}.get(e, 0) for _, e in factors(d))
                   for d in range(1, N)]
        divisors = [d for d in range(1, N) if d % 3 and b[d]]
        for start in range(1, 10):
            residues = [(N-start) % d for d in divisors]
            ninth = (N-start) % 9
            for n in range(start, N, 9):
                v = N-n
                value = sum(b[d] for d, r in zip(divisors, residues) if r == 0) if ninth else 0
                assert value == (1-2*int(v % 3 == 0))*mu(v)
                residues = [(r-9) % d for d, r in zip(divisors, residues)]
                checks["rotations"] += 1
        # Compare prefix sums in the two different orders for selected cutoffs.
        psi = np.zeros(N)
        for n in range(2, N):
            f = factors(n)
            if len(f) == 1:
                psi[n] = math.log(f[0][0])
        for y in (0, 1, N//3, N//2, N-2, N-1):
            direct = sum(psi[n]*(1-2*int((N-n) % 3 == 0))*mu(N-n) for n in range(1, y+1))
            total = 0.
            for d in divisors:
                def ap(m):
                    start = N % m or m
                    return psi[start:y+1:m].sum()
                total += b[d]*(ap(d)-ap(9*d))
            assert abs(total-direct) < 1e-8
            checks["prefix_AP_swaps"] += 1
    return dict(checks)


def matrix_checks():
    rows = []
    for a in (1, 5):
        for size in (16, 32, 64, 128, 256):
            seq = np.array([mu(a+18*j) for j in range(2*size-1)])
            matrix = np.lib.stride_tricks.sliding_window_view(seq, size)
            rank = rank_mod(matrix, 1009)
            norm = np.linalg.norm(matrix.astype(float), 2)
            stable = np.square(matrix).sum() / norm**2
            rows.append([a, size, rank, round(stable, 3)])
    return rows


def boundary_transform():
    # Build the independent spectrum from forms, including nonprimitive ones.
    bound = 1024
    M = 1025
    stamps = []
    for a in range(1, math.isqrt(bound//3)+1):
        for b in range(0, a+1):
            last = (bound+b*b)//(4*a)
            for c in range(a, last+1):
                if b == 0 or b == a or a == c:
                    stamps.append(4*a*c-b*b)
    roots = np.exp(2j*np.pi*np.arange(M)/M)
    frequencies = np.arange(M)
    spectrum = sum((roots[(frequencies*m) % M] for m in stamps),
                   np.zeros(M, dtype=complex))
    integer_counts = np.bincount(stamps, minlength=M)
    terms = 0
    worst = 0.
    # Eight interlaced subsequences of each +9 orbit; reconstruct all n.
    for N in (250, 254, 256):
        for start in range(1, 73):
            v = N-start
            if v % 9 == 0 or v % 4 == 0:
                continue
            e = 3 if v % 3 == 0 else 1
            f = 2 if v % 2 == 0 else 1
            u0 = v//(e*f)
            gamma = 1 if u0 % 4 == 3 else 4
            phase = roots[(-frequencies*gamma*u0) % M]
            update = roots[(frequencies*gamma*(72//(e*f))) % M]
            for n in range(start, N, 72):
                u = (N-n)//(e*f)
                multiplicity = np.dot(phase, spectrum)/M
                expected = int(integer_counts[gamma*u])
                worst = max(worst, abs(multiplicity-expected))
                if all(e1 == 1 for _, e1 in factors(u)):
                    centered = (0, 1, -1)[expected % 3]
                    sign = (-1 if f == 2 else 1)*(-1 if gamma == 1 else 1)
                    assert sign*centered == mu((N-n)//e)
                phase *= update
                terms += 1
    assert worst < 1e-10
    worst_ramanujan = 0.
    for u in range(1, 513):
        coprime = np.array([a for a in range(1, u+1) if math.gcd(a, u) == 1])
        direct = np.exp(2j*np.pi*coprime/u).sum()
        worst_ramanujan = max(worst_ramanujan, abs(direct-mu(u)))
    assert worst_ramanujan < 1e-10
    return dict(boundary_forms=len(stamps), evolved_terms=terms,
                max_fourier_error=float(worst), cyclotomic_orders=512,
                max_cyclotomic_error=float(worst_ramanujan))


def model_checks():
    rows = []
    for N in (500, 5000, 30010):
        n = np.arange(1, N)
        v = N-n
        prime = np.array([factors(i) == [(i, 1)] for i in range(1, N)])
        true = np.where(prime, np.log(n), 0.)
        # Alternate retained sides of consecutive unordered pairs; locally
        # verify the prefix and support identities, with no global grid claim.
        diluted = true.copy()
        pairs = n[(n < v) & prime & prime[::-1]]
        for j, p in enumerate(pairs):
            keep, drop = (p, N-p) if j % 2 == 0 else (N-p, p)
            diluted[keep-1] *= 2
            diluted[drop-1] = 0.
        diluted[N//2-1] = 0.
        assert not np.any(diluted*diluted[::-1])
        fake_set = np.array([i > 1 and math.gcd(i, 30) == 1 and lam(i) > 0
                             for i in range(1, N)])
        fake = fake_set*(true.sum()/fake_set.sum())
        assert not np.any(fake[prime])
        delta = np.array([(int(k % 3 == 0)-0.5)*mu(int(k)) for k in v])
        def sign_trace(k):
            return 0 if k % 9 == 0 else mu(int(k//3 if k % 3 == 0 else k))
        for mode, weights in (("prime", true), ("diluted", diluted), ("even_Omega", fake)):
            reflected = -0.5*np.array([sign_trace(k) for k in v])
            twin = -0.5*np.array([sign_trace(k) for k in n+2])
            assert np.array_equal(reflected, delta)
            twin_direct = np.array([(int(k % 3 == 0)-0.5)*mu(int(k)) for k in n+2])
            assert np.array_equal(twin, twin_direct)
            rows.append(dict(N=N, model=mode,
                             reflected_max=float(np.max(np.abs(np.cumsum(weights*reflected)))),
                             twin_max=float(np.max(np.abs(np.cumsum(weights*twin)))),
                             positive_pairs=int(np.count_nonzero(weights*weights[::-1]))))
        change = diluted-true
        predicted = np.cumsum(change/2 - change*(v == 3))
        assert np.allclose(np.cumsum(change*delta), predicted)
        assert np.max(np.abs(predicted)) <= 4.5*math.log(N)
    with (OUT/"models.csv").open("w") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


if __name__ == "__main__":
    answer = dict(actions=finite_actions(), classes=classes_and_theta(),
                  clock=clock_checks(), geometry=boundary_transform(), model_rows=model_checks(),
                  hankel_a_size_rank_stablerank=matrix_checks())
    (OUT/"checks.json").write_text(json.dumps(answer, indent=2, ensure_ascii=False)+"\n")
    print(json.dumps(answer, ensure_ascii=False))
