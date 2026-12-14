"""Regression, independently replayable dual bounds and information boundaries."""
from copy import deepcopy
from itertools import product
from unittest.mock import patch
import unittest
import layers
import price
import procedure as vm
import sectors


class Depth(unittest.TestCase):
    def test_legacy(self):
        for name,curve in [('m62',[0,2]),('next',[0,9,10]),('chain',[0,32,40]),
                           ('dense',[0,24,40]),('edge',[0,8,8])]:
            p = vm.registered('X28-'+name)
            doc = layers.solve(p)
            self.assertEqual(doc['verified']['curve'],curve)
            with patch.object(layers,'maxflow',side_effect=AssertionError), \
                 patch.object(price,'solve',side_effect=AssertionError):
                self.assertEqual(layers.verify(p,doc['certificate']),doc['verified'])
            code = [['case','X28-'+name],['filter',0],['layers']]
            result = vm.execute(code)
            self.assertEqual(result['value'],curve[-1])

    def test_wrong_witness(self):
        p = vm.registered('X28-next')
        c = layers.solve(p)['certificate']
        for fn in [lambda t:t['table'][0].__setitem__(0,True),
                   lambda t:t['levels'][0]['a'].__setitem__(0,3),
                   lambda t:t['levels'][-1]['flow'].pop(),
                   lambda t:t['levels'][0]['flow'].__setitem__(0,-1),
                   lambda t:t['levels'].pop(),lambda t:t.update(input='x')]:
            bad = deepcopy(c)
            fn(bad)
            with self.assertRaises(ValueError):
                layers.verify(p,bad)

    def test_small_rectangles(self):
        for r,c,m in [([0],[0],[[0]]),([2],[0,2],[[1,3]]),
                ([1,1,1],[1,0,1,1],[[1,1,0,0],[0,1,1,1],[0,1,0,1]]),
                ([2,0,0,0],[0,0,0,2],[[2,0,0,0],[2,2,0,0],[0,2,2,0],[0,0,2,2]])]:
            for a,b,g in [(r,c,m),(c,r,list(map(list,zip(*m))))]:
                p = dict(mode='margins',row=a,col=b,m=g)
                v = layers.solve(p)['verified']
                self.assertEqual(int(price.verify(p,price.solve(p))['value']),v['value'])
                self.assertEqual(v['gains'],sorted(v['gains'],reverse=True))

    def test_guards(self):
        for r,c,m in [([2],[2],[[1]]),([2],[3],[[5]]),([1,-1],[0],[[1],[1]]),
                      ([1],[1],[[True]]),([0],[0],[[0,0]]),([],[],[])]:
            with self.assertRaises(ValueError):
                layers.solve(dict(mode='margins',row=r,col=c,m=m))
        for bad in [[['bands',1,8,211,0,'real']],[['sectors',[13],'global']],
                    [['sectors',[],'real']],[['binary','0x1']],[['layers'],['price']]]:
            with self.assertRaises(ValueError):
                vm.signature(bad)

    def test_only_queried_signs(self):
        self.assertEqual(sectors.specialize([[-3,2,1,3],[-1,-1,2,4]]),'0?11')
        self.assertEqual(sectors.select('0?11',4,{1:-2}.__getitem__),('0011',[1]))
        self.assertEqual(sectors.select('0011',4,{}.__getitem__),('0011',[]))
        with self.assertRaises(ValueError):
            sectors.select('0?11',3,lambda i:1)
        with self.assertRaises(ValueError):
            sectors.unpack(dict(mode='margins',row=[1,0],col=[1,0],m=[[0,1],[1,1]]))

    def test_signed_contraction(self):
        for signs in product((-3,0,3),repeat=3):
            ps = [(k,dict(mode='margins',row=[4-u,8],col=[4-u,8],m=[[4,4],[4,4]]))
                  for k,u in enumerate(signs)]
            t = sectors.binary(ps,'auto')
            self.assertEqual(t['value'],sum(max(0,z) for z in signs))
            self.assertEqual(t['loss'],0)
            for bits in product('01',repeat=3):
                q = sectors.binary(ps,''.join(bits))
                self.assertLessEqual(q['value'],t['value'])
                self.assertEqual(q['value'],layers.solve(q['merged'])['verified']['value'])


if __name__=='__main__':
    unittest.main()
