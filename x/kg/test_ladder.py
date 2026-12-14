"""Test all assignments for small signed tables, then replay a sealed example."""
from collections import defaultdict
from copy import deepcopy
from itertools import product
import json
from pathlib import Path
import unittest

import ladder
import procedure as vm

HERE=Path(__file__).resolve().parents[2]/'experiments/X30'


class Signed(unittest.TestCase):
    def test_exhaustive_cells(self):
        # Each cell is either fixed, single-open, or double-open.
        for cells in product(range(3),repeat=4):
            groups=defaultdict(list)
            for z in product(*(range(1,2) if x==0 else range(1-x,2) for x in cells)):
                a,b,c,d=z
                groups[(a+b,c+d,a+c,b+d)].append(z)
            def mask(k):
                bits=[int(x==k) for x in cells]
                return [bits[:2],bits[2:]]
            for (u,v,w,h),values in groups.items():
                p=dict(m=[[1,1],[1,1]],closed=mask(0),open=mask(2),row=[u,v],col=[w,h])
                proof=ladder.solve(p)
                want=min(sum(x<0 for x in z) for z in values)
                self.assertEqual(ladder.verify(p,proof),want)
                self.assertEqual(ladder.binary(*ladder.checked(p)[:3])>0,want>0)
                free=[[i//2,i%2] for i,col in enumerate(zip(*values)) if len(set(col))>1]
                info=ladder.inspect_support(p,proof)
                self.assertEqual(info['movable'],free)
                self.assertEqual(info['dimension'],int(bool(free)))

    def test_zero_and_one_cycle(self):
        data=json.loads((HERE/'examples.json').read_text())
        for period,d in data.items():
            v=d['receipt']
            self.assertEqual(ladder.path(v['report']),v['chord'])
            self.assertEqual(ladder.solve(v['report']),v['certificate'])
            self.assertEqual(v['support']['dimension'],int(period!='0'))
        self.assertEqual(data['128']['receipt']['chord']['interval'],[-101,101])
        self.assertEqual(data['128']['receipt']['value'],2027)

    def test_tamper(self):
        v=json.loads((HERE/'examples.json').read_text())['128']['receipt']
        for key in ('value','fee','rows','residual','reverse'):
            d=deepcopy(v['certificate'])
            if key=='value': d[key]+=1
            if key=='fee': d['levels'][1][key]+=1
            if key=='rows': d['levels'][0][key].append(-1)
            if key=='residual': d[key][0][0]+=1
            if key=='reverse': d['levels'].reverse()
            with self.assertRaises(ValueError):
                ladder.verify(v['report'],d)
        for p in (dict(m=[[0]],row=[1],col=[1],open=[[0]],closed=[[0]]),
                  dict(m=[[1]],row=[1],col=[1],open=[[1]],closed=[[1]])):
            with self.assertRaises(ValueError):
                ladder.solve(p)

    def test_boundaries(self):
        for code in ([['relabel','global']],[['seal'],['price']],[['shed'],['levels']],
                     [['reflect',4096,6],['cross',True]],[['reflect',4096,4]],
                     [['residues',0]],[['residues',210],['cross',30]]):
            with self.assertRaises(ValueError):
                vm.signature(code)
        self.assertEqual(vm.execute([['case','X28-next'],['filter',8],['profile']])['value'],10)


if __name__=='__main__':
    unittest.main()
