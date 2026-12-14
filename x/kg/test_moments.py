import json
from math import comb
from pathlib import Path
import unittest
import fold
import moments as m
import procedure as vm

HERE=Path(__file__).resolve().parents[2]/'experiments/M65'


class Moments(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cases=json.loads((HERE/'panels.json').read_text())['cases']
        cls.g=cases[0]['actual']
        cls.h=cases[0]['alternative']
        cls.w=next(i for i in json.loads((HERE/'proofs.json').read_text())['positive']
                   if i['mask']==435)['rules'][0]['weights']

    def test_truncation(self):
        r=m.report(self.g,'mixed',5)
        alt=m.truncate(r,4)
        self.assertEqual(m.challenge(alt,self.h),dict(value=0,domain='integer alternative',matched=21))
        with self.assertRaises(ValueError):
            m.challenge(r,self.h)
        with self.assertRaises(ValueError):
            m.truncate(alt,5)
        small=m.retain(alt,[[1,1],[1,2]])
        self.assertEqual(len(small['values']),17)
        with self.assertRaises(ValueError):
            m.retain(small,[[2,1]])
        self.assertEqual(m.truncate(small,2),m.retain(m.report(self.g,'mixed',2),[[1,1]]))
        with self.assertRaises(ValueError):
            m.minor2(small,self.w)

    def test_dual(self):
        r=m.report(self.g,'total',5)
        self.assertEqual(m.minor(r,[1,3,4,6,7])['integer_lower'],26907)
        for k in range(1,6):
            sub=m.truncate(r,k)
            self.assertEqual(max(0,m.Q(m.best(sub)['value'])),m.Q(m.bound(sub,'min')['value']))
        for roots in ([2],[1,3,5],[1,3,4,6,7,8]):
            with self.assertRaises(ValueError):
                m.minor(r,roots)
        with self.assertRaises(ValueError):
            vm.expand([['hitgrid',self.g],['report','total',True],['minor',[1]]])
        for k in (12,13):
            mat=json.loads((HERE/'thresholds.json').read_text())[str(k)]['lift']
            x,y=([ [max(s*t,0) for t in row] for row in mat ] for s in (1,-1))
            self.assertEqual(m.report(x,'mixed',k),m.report(y,'mixed',k))
            self.assertNotEqual(m.report(x,'total',k+1),m.report(y,'total',k+1))

    def test_fold(self):
        code=[['hitgrid',self.g],['fold',self.w],['tighten']]
        out=vm.execute(code)
        self.assertEqual(set(out['report']),{'kernel','left','right','score'})
        self.assertEqual(out['reading']['integer_lower'],11774)
        self.assertNotIn('report',vm.execute(code,trace=False))
        self.assertEqual(out['reading']['before'],m.minor2(m.report(self.g,'mixed',5),self.w)['value'])
        # Negative interaction terms of distinct degrees have rank two.
        with self.assertRaisesRegex(ValueError,'rank'):
            fold.factor([[1,1,-1],[2,2,-1]])
        with self.assertRaisesRegex(ValueError,'fails'):
            fold.factor([[1,1,1]])
        with self.assertRaises(ValueError):
            vm.expand([['hitgrid',self.g],['fold',self.w],['zero','min']])
        for i in range(8):
            for j in range(8):
                grid=[[0]*8 for _ in range(8)]
                grid[i][j]=1
                self.assertLessEqual(m.Q(fold.tighten(fold.project(grid,self.w))['value']),int(i==j==0))

    def test_repeated(self):
        codes=[[['hitgrid',g],['report','total',5],['minor',[1,3,4,6,7]]] for g in (self.g,self.h)*3]
        bundle=vm.learn(codes)
        self.assertLess(bundle['after'],bundle['before'])
        for a,b in zip(codes,bundle['programs']):
            self.assertEqual(vm.execute(a),vm.execute(b,bundle['defs']))
