"""Small independent checks for the digit and sign conventions."""
from itertools import combinations, permutations, product
from math import gcd, isqrt
import unittest

import carry
import blind


class TestCarry(unittest.TestCase):
    def test_word_and_flip(self):
        for d in range(3, 50, 2):
            for m in range(d):
                for k in (1, 4, 13):
                    a, b = (carry.word(t, d, k) for t in (m, -m))
                    self.assertEqual(a, (m << k)//d)
                    self.assertEqual(a+b, (1 << k)-1 if m else 0)

    def test_packet_against_separate_moduli(self):
        ds = [3, 9, 5, 25, 7]
        least = carry.sieve(26)
        k = carry.WIDTH
        for m in (1, 3, 5, 9, 15, 25, 47, 63, 1575):
            def digits(t, d):
                return [((t << j)//d) % 2 for j in range(1, k+2)]
            first, second, third, odd, cross = carry.packet(m, ds, least, carry.kernel(k, [3]))
            words = [digits(m, d) for d in ds]
            self.assertEqual(first, list(map(sum, zip(*words))))
            self.assertEqual(second, [sum(v[i]*v[j] for v in words) for i, j in carry.PAIRS])
            self.assertEqual(third, sum(a*b*c for v in words
                                        for a, b, c in combinations(v[:k], 3)))
            def signed(x):
                return sum((1-2*a)*(1-2*b)*(1-2*c) for d in ds
                           for a, b, c in combinations(digits(x, d)[:k], 3))
            self.assertEqual(2*odd, signed(m)-signed(-m))
            r = {d: [x-y for x, y in zip(digits(-m, d), digits(m, d))] for d in ds}
            naive = sum(r[d][i]*r[e][j] for d, e in product(ds, repeat=2)
                        if least[d] != least[e] for i, j in combinations(range(k), 2)
                        if j-i <= 2)
            self.assertEqual(cross, naive)

    def test_rearrangement(self):
        vals = [-8, -2, 1, 4]
        for mass in range(9):
            exact = max(-sum(w*v for w, v in zip(ws, vals))
                        for ws in product(range(3), repeat=4) if sum(ws) == mass)
            self.assertEqual(carry.worst(vals, mass, 2), exact)

    def test_all_720_matches(self):
        w, b = 7776, 6
        n = w*b
        def prime(t):
            return t >= 2 and all(t % p for p in range(2, isqrt(t)+1))
        c = [[0]*b for _ in range(b)]
        for x in range(1, w//2, b):
            if x <= isqrt(n) or gcd(x, w) != 1:
                continue
            left = [i for i in range(b) if prime(x+i*w)]
            right = [i for i in range(b) if prime(n-x-i*w)]
            for i, j in product(left, right):
                c[i][j] += 1
        out = blind.read(w)['all_hits']
        self.assertEqual(out['T'], sum(map(sum, c)))
        self.assertEqual(out['E'], sum(t*t for row in c for t in row))
        self.assertEqual(out['forced'], 205)
        for perm in permutations(range(b)):
            counts = [c[i][j] for i, j in enumerate(perm)]
            self.assertGreaterEqual(sum(counts), out['forced'])
            self.assertGreaterEqual(sum(t > 0 for t in counts), out['cells_forced'])

    def test_free_stride(self):
        for n in (65528, 65536, 65542):
            row = blind.split(n)
            out, w = row['all_hits'], row['W']
            self.assertGreater(out['excess'], 0)
            least = carry.sieve(n)
            cells = [[sum(least[x+i*w] == x+i*w and least[n-x-j*w] == n-x-j*w
                          for x in range(3, w, 2)) for j in range(6)] for i in range(6)]
            self.assertEqual(out['T'], sum(map(sum, cells)))
            self.assertEqual(out['E'], sum(t*t for row in cells for t in row))
            self.assertEqual(out['cells_forced'], 6)
            self.assertTrue(all(min(row) > 0 for row in cells))
            hits = [sum(cells[i][j] for i, j in enumerate(perm)) for perm in permutations(range(6))]
            self.assertGreaterEqual(min(hits), out['forced'])
            g = sum(cells[i][i] for i in range(6))
            e = sum(cells[i][i]**2 for i in range(6))
            u, v = out['T']-g, out['E']-e
            erased = u*u-30*v
            self.assertLessEqual(erased, 0)
            self.assertEqual(erased+2*u*g+g*g-30*e, out['excess'])
            if n == 65536:
                self.assertEqual((min(hits), g, out['excess'], erased), (411, 435, 1053016, -93869))


if __name__ == '__main__':
    unittest.main()
