"""Exercise M67 against unrestricted words and existing task frames."""
from itertools import product
import unittest

import atlas
import memory
import procedure as vm
import pulse
import trade


def hist(words,n):
    return [[sum(v==((x&~t)|(y&t)) for x,y in words) for v in range(n)] for t in range(n)]


class Trades(unittest.TestCase):
    def test_tensor(self):
        for n in [2,4,8,16]:
            diagonal = list(zip(range(n),range(n)))
            anti = [(x,x^(n-1)) for x in range(n)]
            self.assertEqual(hist(diagonal,n),hist(anti,n))
            d = trade.invert(hist(diagonal,n))
            self.assertEqual(d['signed'],[[x,y,1] for x,y in anti])
        for x,y in product(range(8),repeat=2):
            v = trade.invert(hist([(x,y)],8))
            self.assertEqual(v['nonnegative'],not x&y)
            self.assertEqual(sum(abs(a) for _,_,a in v['signed']),3**((x&y).bit_count()))
            for t in range(8):
                self.assertEqual(sum(a for u,w,a in v['signed'] if (u&~t)|(w&t)==(x&~t)|(y&t)),1)
            self.assertTrue(all(not u&w and abs(a)==1 for u,w,a in v['signed']))

    def test_guard(self):
        for v in ([],[[1]],[[1,0],[1,1]],[[1,0],[False,1]],[[0,0],[0,-1]]):
            with self.assertRaises(ValueError):
                trade.invert(v)
        for op in [['span',True,1],['span',4,0],['arms',[['a'],['a']]],
                   ['arms',[['a'],[]]],['match',False]]:
            with self.assertRaises(ValueError):
                vm.signature([op])
        with self.assertRaises(ValueError):
            vm.execute([['fiber','M64-real'],['project',['T0']],['balance'],['invert']])
        with self.assertRaises(ValueError):
            vm.execute([['fiber','X29-avoid'],['balance'],['span',4,210],['match',1]])

    def test_pairs(self):
        d = trade.Pool(dict(reads=['T0','T1'],rows=[
            ['1',0,[0,0]],['2',1,[1,1]],['3',0,[0,1]],['4',0,[1,0]]]))
        self.assertIsNone(d.match(1))
        self.assertEqual(d.match(2)['gap'],1)
        self.assertEqual(d.nohit(['1','2'])['signed'],[[0,1,1],[1,0,1]])
        self.assertFalse(d.check([['1'],['3']])['valid'])
        d.restrict(2,2)
        self.assertIsNone(d.match(2))
        self.assertFalse(d.check([['1','2'],['3','4']])['valid'])
        with self.assertRaises(ValueError):
            d.nohit(['1','3'])
        with self.assertRaises(ValueError):
            d.restrict(1,1)
        with self.assertRaises(ValueError):
            vm.execute([['fiber','M64-real'],['balance'],['match',3]])

    def test_budget_boundary(self):
        header = dict(role='lead',target='t',world='w',controls=['case:a','case:b'])
        keys = ['case:a','case:b','fact:one','fact:two','il:x','tool:y']
        for limit in range(270,780):
            spec = memory.request(dict(header,limit=limit),keys,keys,keys[2:4])
            try:
                v = memory.allocate(spec,lambda k:[k]*3)
            except pulse.FrameTooSmall:
                continue
            for group,ids in [('observations',keys[2:4]),('controls',keys[:2])]:
                expect = set(ids) if v['header'][group]['complete'] else set()
                self.assertEqual(set(ids)&v['cards'].keys(),expect)
            self.assertLessEqual(memory.size(v),limit)

    def test_live(self):
        db = atlas.connect()
        self.addCleanup(db.close)
        with self.assertRaisesRegex(ValueError,'stale or missing'):
            memory.controls(db,'task:support-price',['case:M64-real'])
        for item in atlas.records('x/kg/controls.jsonl'):
            task = item['task']
            group = memory.state(db,task)['header']['controls']
            self.assertEqual(set(group['ids']),set(item['ids']))
            for role in ('lead',*pulse.ROLES):
                v = pulse.frame(db,task,role)
                self.assertLessEqual(memory.size(v),4096)
                self.assertEqual(v['header']['controls'],group)
                self.assertTrue(set(group['ids'])<=v['cards'].keys())


if __name__=='__main__':
    unittest.main()
