from math import isqrt
import json
import unittest
import numpy as np

from search import HERE, panels, PLAN, numbers, program, test as evaluate, vm
import frames
import synthesize


class Verification(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.n = numbers('test')[0]
        cls.input = panels.Source(cls.n)
        cls.rows = cls.input.rows(cls.n)

    def test_freeze(self):
        groups = [set(numbers(p)) for p in ('discovery','validation','test')]
        self.assertEqual([len(s) for s in groups],[16,16,32])
        self.assertEqual(len(set.union(*groups)),64)
        locked = json.loads((HERE/'train.json').read_text())
        self.assertEqual(len(locked['discovery']),75)
        with self.assertRaisesRegex(ValueError,'changed training'):
            evaluate(dict(locked,chosen=[-1,0,0]))
        fitted = frames.fit(json.loads((HERE/'costs.json').read_text()))
        self.assertEqual(fitted['policy'],frames.memory.POLICY)
        self.assertEqual(len(fitted['trials']),24)
        self.assertEqual(PLAN['h'],panels.H)

    def test_sieve(self):
        rows = self.rows
        for x in rows.x[::791]:
            for n in (int(x),self.n-int(x)):
                p = next((i for i in range(2,isqrt(n)+1) if n%i==0),n)
                self.assertEqual(int(self.input.p[n]),int(p==n))
                self.assertEqual(int(self.input.factor[n]),min(4096,p))
        self.assertTrue(np.all(np.diff(rows.x)>0))
        self.assertTrue(np.all(rows.x%2==1))
        for a in [rows.x,self.n-rows.x]:
            self.assertTrue(np.all(np.gcd(a,panels.H)==1))

    def test_strata(self):
        for k,a,b in [(1,211,211),(16,31,211),(64,89,127)]:
            marked = self.rows.group(k).mark(a,b)
            right = marked.rotate('right')
            avoid = marked.rotate('avoid')
            labels = 2*(marked.key//4)+(marked.key%2)
            for label in np.unique(labels):
                mask = labels==label
                np.testing.assert_array_equal(right.right[mask],np.roll(marked.right[mask],1))
            self.assertEqual(avoid.reports(),marked.reports())
            for layer in np.unique(marked.key):
                mask = marked.key==layer
                l,r = marked.left[mask],marked.right[mask]
                self.assertEqual(avoid.right[mask].sum(),r.sum())
                self.assertEqual(int(l@avoid.right[mask].astype(np.int64)),max(0,l.sum()+r.sum()-len(l)))
            for w in PLAN['controls']:
                code = program(self.n,(k,a,b),w)
                r = vm.execute(code,panels=self.input)
                self.assertEqual(r['reduction'],'general' if w=='global' else 'screen00')
                generic = vm.execute(code,panels=self.input,specialize=False)
                self.assertEqual(dict(r,reduction='general'),generic)

    def test_rule(self):
        expected = json.loads((HERE/'rule.json').read_text())
        self.assertEqual(vm.encode(synthesize.synthesize()),vm.encode(expected))
        bad = expected['unmarked']
        self.assertNotEqual(bad['correct'],bad['predicted'])
        self.assertEqual(vm.price_reports([(0,bad['report'])])[0][1],bad['correct'])

    def test_erased_guarantee(self):
        from flip import NS,code
        self.assertGreater(NS[0],numbers('test')[-1])
        self.assertEqual(code(NS[0],7,'real'),vm.library()['X29-flip'])
        receipt = vm.command('@X29-flip')
        self.assertEqual((receipt['reduction'],receipt['value']),('general',720))
        report = receipt['example']['problem']
        self.assertEqual(vm.price_reports([(0,report)],True),[[0,0]])
        marked = self.rows.group(1).mark(211,211)
        blurred = marked.flip(7)
        for w in ('right','avoid'):
            rotated = blurred.rotate(w)
            self.assertFalse(rotated.right[rotated.hidden==1].any())
            if w=='avoid':
                self.assertEqual(blurred.reports(),rotated.reports())
        np.testing.assert_array_equal(blurred.flip(7).key,marked.key)
        for d in (0,8,True):
            with self.assertRaises(ValueError):
                vm.expand(code(NS[0],d,'real'))


if __name__=='__main__':
    unittest.main()
