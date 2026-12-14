from copy import deepcopy
from itertools import product
import json
from pathlib import Path
import unittest

import weave


class Readout(unittest.TestCase):
    def test_projected_rank_against_all_systems(self):
        # 2 row bits, 1 nuisance variable. Include loops, duplicates, zero rows.
        for system in product(list(product(range(8),range(2))),repeat=3):
            s = weave.solve(system,2)
            models = {n & 3 for n in range(8)
                      if all(bin(n & b).count('1')%2==r for b,r in system)}
            if models:
                self.assertEqual(len(models),1<<s['free'])
                self.assertIn(sum(1<<j for j in s['ones']),models)
                if 'anchor' in s:
                    self.assertEqual(len({n&1 for n in models}),1)
            else:
                x = y = 0
                for j in s['conflict']:
                    x ^= system[j][0]
                    y ^= system[j][1]
                self.assertEqual((x,y),(0,1))

    def test_inputs(self):
        for word in ('3/1..2/^','0/%1..2/^','3&3/%1..2/^','3/%4..1/^','3/%1..2/^0'):
            with self.assertRaises(ValueError):
                weave.parse(word)
        for rows in ([3,3],[2,4],[0,3],[],[3.0]):
            with self.assertRaises(ValueError):
                weave.synthesize(dict(rows=rows,bound=10),'3/%1..2/^')
        with self.assertRaises(ValueError):
            weave.synthesize(dict(rows=[3,6],bound=5,labels=[1,0]),'3/%1..3/^')

    def test_degree_and_coverage(self):
        r = weave.synthesize(dict(rows=[6,10],bound=5),'1/%1..2/^')
        self.assertIn('degree',r['unsupported'])
        self.assertTrue(weave.verify(r))
        twice = weave.synthesize(dict(rows=[4],bound=2),'1/%1..2/^')
        self.assertIn('blind_conflict',twice)
        self.assertTrue(weave.verify(twice))

    def test_blind(self):
        data = json.loads((Path(__file__).resolve().parents[2]/'experiments/X26/rows.json').read_text())
        word = '3&11&33/%1..520/^7'
        r = weave.synthesize(data,word,True)
        self.assertTrue(weave.verify(r))
        self.assertEqual(r,weave.synthesize(dict(data,rows=data['rows'][::-1]),word,True))
        self.assertEqual({k:v['m'] for k,v in r['signatures'].items()},
                         {'0':463,'1':515,'both':389})
        self.assertEqual(r['pairs'],240)
        self.assertEqual(r['blind_free'],1)
        for key in ('anchor','g','ones'):
            bad = deepcopy(r)
            bad['signatures']['1'][key].clear()
            self.assertFalse(weave.verify(bad))
        bad = deepcopy(r)
        bad['witnesses']['1'] = []
        self.assertFalse(weave.verify(bad))

    def test_loops_and_triangles(self):
        tri = [(3,0,1,2),(3,1,2,3),(3,2,3,1)]
        self.assertEqual(len(weave.short_cycle(tri,5,7)),4)
        self.assertIsNone(weave.short_cycle(tri,5,3))
        self.assertIsNone(weave.short_cycle(tri[:2],5,9))
        self.assertEqual(weave.short_cycle(tri,1,3),[0,0])


if __name__=='__main__':
    unittest.main()
