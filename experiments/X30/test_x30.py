"""Check joint prices against enumeration, independently of arithmetic labels."""
from itertools import product
import unittest

from trial import vm
import numpy as np
import reflection


class Joint(unittest.TestCase):
    def test_all_two_by_two(self):
        # A cell has 0, 1 or 2 slots. Some slots can avoid a pair for free.
        records=[]
        for data in product([(m,f) for m in range(3) for f in range(m+1)],repeat=4):
            m,f=zip(*data)
            possible={}
            for z in product(*(range(x+1) for x in m)):
                a,b,c,d=z
                key=((a+b,c+d),(a+c,b+d))
                cost=sum(max(0,x-y) for x,y in zip(z,f))
                possible[key]=min(cost,possible.get(key,cost))
            records.extend((m,f,r,c,v) for (r,c),v in possible.items())
        m,f,r,c,v=map(np.array,zip(*records))
        price,_=reflection.allocate(m.reshape(-1,2,2),f.reshape(-1,2,2),r,c)
        np.testing.assert_array_equal(price,v)
        with self.assertRaises(ValueError):
            reflection.allocate(m[:1].reshape(-1,2,2),f[:1].reshape(-1,2,2),r[:1]+2,c[:1]+2)

    def test_product_boundary(self):
        s=reflection.Source(1048636,6)
        for p,q in ((12,18),(25,27),(312,468),(648,972)):
            a=reflection.independent(s,p,q)
            self.assertEqual(a['overloaded'],reflection.independent(s,q,p)['overloaded'])
            if p==648:
                self.assertEqual(a['verdict'],'unknown')
            if p==12:
                self.assertEqual(a['verdict'],'zero-attainable')
        with self.assertRaises(ValueError):
            reflection.independent(s,65537,65536)

    def test_cut_domain(self):
        for args in ((6,5,1),(6,10,3),(1,257,1)):
            with self.assertRaises(ValueError):
                reflection.cuts(None,*args)
        code=[['reflect',1048608,6],['periodcuts',156,156,6]]
        summary=vm.execute(code)['verified']
        self.assertEqual(summary,dict(eligible=1,separated=1,successes=[156]))

    def test_two_receipts(self):
        code=[['reflect',1048608,6]]
        joined=vm.execute(code+[['cross',156]])['verified']
        self.assertEqual((joined['alone'],joined['joint'],joined['lcm']),([0,0],1,8))
        for q in (312,468):
            data=vm.execute(code+[['residues',q],['endpoints']])['verified']
            self.assertEqual(data['worlds']['avoid']['pairs'],0)
        group=reflection.Source(1048608,6).lock(312)
        bits=group.vector(False)
        bits[5]=False
        with self.assertRaises(ValueError):
            group.check(bits)


if __name__=='__main__':
    unittest.main()
