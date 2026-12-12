"""Independent small-scale checks, using only the Python standard library."""
import json
import unittest
from fractions import Fraction
from itertools import product
from math import gcd
from random import Random

import codec
import f3
import machine
import train
import window

META = json.loads((window.HERE / 'model.json').read_text())


def dense_rank(cols, p):
    # Row reduction with the opposite pivot order to window.push.
    rows = [list(row) for row in zip(*cols)]
    r = 0
    for j in range(len(cols)):
        pivot = next((i for i in range(r, len(rows)) if rows[i][j] % p), None)
        if pivot is None:
            continue
        rows[r], rows[pivot] = rows[pivot], rows[r]
        inv = pow(rows[r][j], -1, p)
        for i in range(r+1, len(rows)):
            c = inv*rows[i][j]
            rows[i] = [(x-c*y) % p for x, y in zip(rows[i], rows[r])]
        r += 1
    return r


class M01(unittest.TestCase):
    def test_planes(self):
        for x, y in product(product(range(3), repeat=3), repeat=2):
            self.assertEqual(f3.add(f3.pack(x), f3.pack(y)),
                             f3.pack(a+b for a, b in zip(x, y)))

    def test_kernel(self):
        rng = Random(400)
        cols = [[rng.randrange(3) for _ in range(32)] for _ in range(51)]
        packed = list(map(f3.pack, cols))
        rules = list(f3.kernel(packed))
        self.assertEqual(len(rules), len(cols)-dense_rank(cols, 3))
        for v in rules:
            self.assertEqual(f3.dot(f3.sparse(v), packed), f3.ZERO)
        for p in (2, 3, 5, 521):
            basis = {}
            for col in cols:
                window.push(basis, dict(enumerate(col)), p)
            self.assertEqual(len(basis), dense_rank(cols, p))

    def test_refit(self):
        data = machine.batch(train.PORTS, machine.inputs(3, 640, 1, 14, 123), 234)
        basis = list(machine.relearn(data, META['model']['rules']))
        self.assertEqual(len(basis), 1)
        self.assertEqual(list(train.norm(basis[0])), META['model']['lut'])

    def test_lift(self):
        h, lut = 50, META['model']['lut']
        cuts = window.rays(h)
        vectors = list(window.features(cuts, h, window.coeffs(lut)))[1:]
        for seed in range(5):
            t = machine.raw(h, seed)
            for v, (a, d) in zip(vectors, cuts):
                value = 0
                for k, c in v.items():
                    p, q = divmod(k, h+1)
                    value += c*((t[p] % 3)*(t[q] // 3)-(t[q] % 3)*(t[p] // 3))
                self.assertEqual(value % 3, lut[machine.address(a, d-a, t)])

    def test_instances(self):
        # The two anchors have denominators <= h, so their LCM is <= h^2.
        h = 9
        rid, signs, tail = window.compile_rule(META)
        fast = window.instances((h, signs, tail, 0, 1))
        ids = {Fraction(a, d): i for i, (a, d) in enumerate(window.rays(h), 1)}
        brute = set()
        for n in range(3, h*h+1):
            for a in range(1, n-1):
                for b in range(1, n-a):
                    if gcd(a, b, n) != 1:
                        continue
                    values = machine.sums((a, b, n-a-b))
                    row = []
                    for j, s in META['model']['rules'][rid]:
                        u, v = machine.run(META['ports'][j], values)
                        x = Fraction(min(u, v), u+v)
                        if x.denominator > h:
                            break
                        if u != v:
                            row.append(s * ids[x] * (1 if u < v else -1))
                    else:
                        if row:
                            brute.add(min(tuple(sorted(row)), tuple(sorted(-k for k in row))))
        self.assertTrue(brute)
        self.assertEqual(fast, brute)

    def test_archive(self):
        archive = json.loads((window.HERE / 'genome.json').read_text())
        for p in codec.verify(archive):
            self.assertEqual(p['rank'], sum(v for d, v in p['jumps']))
            self.assertEqual(archive['info']['cuts'] - p['rank'] - p['generated'],
                             sum(k for d, end, k in p['bars'] if not end))
        archive['program'][1] += 1
        with self.assertRaises(ValueError):
            codec.verify(archive)


if __name__ == '__main__':
    unittest.main()
