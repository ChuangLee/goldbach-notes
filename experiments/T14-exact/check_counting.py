"""Small exact checks for the integer congruences and the function-field examples."""

from itertools import combinations, permutations, product
from math import factorial, gcd, isqrt, lcm


def prime_exponents(n):
    exponents = []
    d = 2
    while d * d <= n:
        e = 0
        while n % d == 0:
            e += 1
            n //= d
        if e:
            exponents.append(e)
        d += 1
    if n > 1:
        exponents.append(1)
    return exponents


def check_integers(limit):
    primes = {n for n in range(2, limit) if all(n % d for d in range(2, isqrt(n) + 1))}
    divisors = [sum(n % d == 0 for d in range(2, n)) for n in range(limit)]
    factors = {n: prime_exponents(n) for n in range(2, limit)}
    for m in (2, 3, 5, 16, limit + 1):
        v = {
            n: m ** (len(es) - 1) if gcd(*es) == 1 else 0
            for n, es in factors.items()
        }
        for n in range(4, limit + 1, 2):
            left = range(2, n // 2 + 1)
            g = sum(a in primes and n - a in primes for a in left)
            ordered = sum(a in primes and n - a in primes for a in range(2, n - 1))
            assert ordered == 2 * g - (n // 2 in primes)
            colored = sum(m ** (divisors[a] + divisors[n - a]) for a in left)
            block_count = sum(v[a] * v[n - a] for a in left)
            assert g % m == colored % m == block_count % m
            if m > n // 2:
                assert colored % m == g
    print(f"Integer identities verified at each even N from 4 through {limit}.")


def check_cycle_classes():
    for n in (4, 6, 8):
        types = {}
        for perm in permutations(range(n)):
            unseen = set(range(n))
            lengths = []
            while unseen:
                pos = min(unseen)
                length = 0
                while pos in unseen:
                    unseen.remove(pos)
                    pos = perm[pos]
                    length += 1
                lengths.append(length)
            if len(lengths) == 2 and all(x in {2, 3, 5, 7} for x in lengths):
                key = tuple(sorted(lengths))
                types[key] = types.get(key, 0) + 1
        expected = {
            (p, n - p): factorial(n) // (p * (n - p) * (2 if 2 * p == n else 1))
            for p in (2, 3, 5, 7) if p <= n - p and n - p in {2, 3, 5, 7}
        }
        assert types == expected
        print(f"S_{n} two-prime cycle classes and sizes: {types}.")


def partitions(total, least=1):
    if total == 0:
        yield ()
    for k in range(least, total + 1):
        for tail in partitions(total - k, k):
            yield (k,) + tail


def alternating_graph(n):
    primes = {p for p in range(2, n + 1) if prime_exponents(p) == [1]}
    edges = set()
    vertices = set()
    for shape in partitions(n):
        if (n - len(shape)) % 2:
            continue
        order = lcm(*shape)
        neighbors = sorted(p for p in primes if order % p == 0)
        vertices.update(neighbors)
        edges.update(combinations(neighbors, 2))
    return vertices, edges


def check_graphs():
    graphs = {n: alternating_graph(n) for n in range(7, 25)}
    for n in range(8, 25, 2):
        vertices, edges = graphs[n]
        old_vertices, old_edges = graphs[n - 1]
        assert vertices == old_vertices
        assert edges - old_edges == {
            (p, q) for p, q in combinations(sorted(vertices), 2) if p + q == n
        }
    assert graphs[13][0] - graphs[12][0] == {13}
    assert graphs[12][1] == graphs[13][1]
    print("A_12 to A_13 adds vertex 13 and zero edges.")


def monic(degree, p):
    return (coefs + (1,) for coefs in product(range(p), repeat=degree))


def is_irreducible(f, p):
    degree = len(f) - 1
    for d in range(1, degree // 2 + 1):
        for divisor in monic(d, p):
            rem = list(f)
            for j in range(degree, d - 1, -1):
                leading = rem[j]
                for k, c in enumerate(divisor):
                    rem[j - d + k] = (rem[j - d + k] - leading * c) % p
            if not any(rem[:d]):
                return False
    return True


def count_pairs(f, p):
    total = 0
    for a in monic(len(f) - 2, p):
        if is_irreducible(a, p):
            b = tuple((x - y) % p for x, y in zip(f, a + (0,)))
            total += is_irreducible(b, p)
    return total


def check_fields():
    for p in (3, 5, 7):
        counts = {count_pairs(f, p) for f in monic(2, p)}
        assert counts == {(p - 1) // 2}
        print(f"F_{p}, every monic quadratic: R = {(p - 1) // 2}.")
    for p in (3, 5):
        for c in (0, 1):
            f = (c, p - 1) + (0,) * (p - 2) + (1,)
            count = count_pairs(f, p)
            assert count % p == 0
            if p == 3:
                assert count == (3 if c == 0 else 0)
            print(f"F_{p}, F=t^{p}-t+{c}: R = {count}.")


if __name__ == "__main__":
    check_integers(256)
    check_cycle_classes()
    check_graphs()
    check_fields()
