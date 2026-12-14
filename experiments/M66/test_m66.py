import unittest
from scan import vm,panels,bands,layers,numbers,code,np
from catalog import programs


class Integration(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.n = numbers('primary')[0]
        cls.source = panels.Source(cls.n)
        cls.rows = cls.source.rows(cls.n)

    def test_transfer(self):
        lib = vm.catalog()
        for row in programs():
            self.assertEqual(lib[row['id']],row)
        a = vm.execute(lib['M66-depth']['body'],panels=self.source)
        b = vm.execute(lib['M66-cut8']['recipe'],vm.library(),panels=self.source)
        c = vm.command('@M66-signed')
        self.assertEqual(a['reports'],b['reports'])
        self.assertEqual(a['proofs'],c['proofs'])
        self.assertEqual(a['value'],b['value'])
        self.assertEqual(c['value'],2210)
        self.assertEqual(vm.execute(code(self.n,3,8,'real',40),panels=self.source)['value'],0)

    def test_preserve(self):
        for lag in [0,40]:
            def one(w):
                return bands.make(self.source,self.rows,3,8,211,lag,w)
            a,b,c = [one(w) for w in ['real','right','avoid']]
            self.assertEqual(a.reports(),c.reports())
            for k in np.unique(a.strata):
                keep = a.strata==k
                np.testing.assert_array_equal(b.right[keep],np.roll(a.right[keep],1))
            self.assertFalse(b.right[a.actual].any())
            self.assertFalse(c.right[a.actual].any())
            self.assertLessEqual(c.audit()['truth'],a.audit()['truth'])

    def test_ill_typed(self):
        for wrong in [[['panel',self.n],['key',1],['binary','1']],
                      [['panel',self.n],['sectors',[211],'global'],['binary','auto']],
                      [['panel',self.n],['bands',3,8,211,0,'real'],['layers']]]:
            with self.assertRaises(ValueError):
                vm.expand(wrong)
        for c in [code(self.n,3,8,'real',1),code(self.n,16,10000,'real')]:
            with self.assertRaises(ValueError):
                vm.execute(c,panels=self.source)


if __name__=='__main__':
    unittest.main()
