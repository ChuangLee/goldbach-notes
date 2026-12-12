import json
import sys
import unittest

from blind import ROOT, erase, extract, refine, replay

sys.path.insert(0, str(ROOT.parent / 'M01'))
from codec import verify

FIELDS = json.loads((ROOT/'prediction.json').read_text())['fields']
TAPE = json.loads((ROOT/'tape.json').read_text())['tape']


class M03(unittest.TestCase):
    def test_prefix(self):
        data = verify(json.loads((ROOT.parent / 'M01/genome.json').read_text()))
        for record in data:
            record['bars'] = [[None, d, t] for d, t, k in record['bars'] for _ in range(k)]
        self.assertEqual(extract(dict(records=data)), [x for x in TAPE if x[0] <= 384])

    def test_swap(self):
        a, b = map(FIELDS.index, (19, 31))
        for h in (372, 373, 418, 419):
            edges = [row for row in TAPE if row[0] <= h]
            perm, graph = erase(edges, len(FIELDS), 441)
            x, y = perm[a], perm[b]
            ren = {x: y, y: x}
            swapped = [(tag, tuple(sorted(ren.get(i, i) for i in edge))) for tag, edge in graph]
            self.assertEqual(sorted(swapped) == sorted(graph), 373 <= h <= 418)
            s, _ = refine(len(FIELDS), graph)
            self.assertEqual(s[x] == s[y], 373 <= h <= 418)

    def test_cut(self):
        self.assertLess(replay(TAPE, FIELDS, 384, 0, (1, 2))[0], 13)
        for h in range(311, 421):
            self.assertEqual(replay(TAPE, FIELDS, h, 155, (2, 3))[0], 13)


if __name__ == '__main__':
    unittest.main()
