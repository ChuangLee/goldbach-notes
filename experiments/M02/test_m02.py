import itertools
import unittest

from mine import solve
from run import generate, grades, load
from split import decode, descend, machine, pair, read_bits, stream, synthesize, walk, taps


class NoTarget(list):
    def __getitem__(self, j):
        if j == 1:
            raise AssertionError('masked address')
        return super().__getitem__(j)


class M02(unittest.TestCase):
    def test_hidden(self):
        tables = load()
        for table in tables.values():
            table[1] = NoTarget(table[1])
        m = machine()
        codec = synthesize(m)
        states = decode(stream(tables, m, codec), codec)
        tape = {n: t[2][2] for n, t in tables.items()}
        tape[2] = 0
        for n in range(4, 513, 2):
            self.assertEqual(pair(states, m, n)[0], descend(tape, n))

    def test_transition(self):
        m = machine()
        states = list(walk(m, 202))
        for a, b in itertools.product(range(101), repeat=2):
            self.assertEqual(m['op'][states[a]][states[b]], states[a+b])
            self.assertEqual(m['output'][states[a]], (int(a == 1), (-1)**a))
        self.assertEqual(synthesize(m)['counts'], [0, 0, 2])

    def test_random(self):
        g = grades(512, True)
        tables = generate(g)
        m = machine()
        codec = synthesize(m)
        states = decode(stream(tables, m, codec), codec)
        for n in range(4, 65, 2):
            direct = [sum(g[a] == g[n-a] == 1 for a in range(1, n)),
                      sum((-1)**(g[a]+g[n-a]) for a in range(1, n))]
            self.assertEqual(pair(states, m, n), direct)

    def test_packet(self):
        from run import HERE
        import json
        bits = [0]+list(map(int, (HERE/'bits.txt').read_text().strip()))
        program = json.loads((HERE/'program.json').read_text())
        m = machine()
        self.assertEqual(stream(load(), m, synthesize(m)), bits[:2049])
        for i, gate in enumerate(program['gates']):
            self.assertEqual(json.loads(json.dumps(taps(m, synthesize(m), bool(i)))), gate)
            out = read_bits(bits, gate)
            g = grades(len(out))
            self.assertEqual(out[1:], [(int(d == 1), (-1)**d) for d in g[1:len(out)]])

    def test_sparse(self):
        x = [[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 2, 0]]
        fit, rank, _ = solve(x, [3, 6, 1])
        self.assertEqual((fit, rank), ({3: 3, 2: 1}, 3))


if __name__ == '__main__':
    unittest.main()
