"""A recorded input never needs the arithmetic panel dependency."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import atlas
import procedure as vm


class Programs(unittest.TestCase):
    def test_types(self):
        for bad in ([],[['case','X28-next']], [['panel',True]], [['panel',2**25+1]],
                    [['call','missing']], [['case','X28-next'],['solve']], [['exec','x']],
                    [['filter',False]], [['control','case']], [['project',['a','a']]],
                    [['table','X28-cover-bound'],['drop',''],['solve']]):
            with self.subTest(bad=bad),self.assertRaises(ValueError):
                vm.expand(bad)
        for op,arg in [('filter',False),('control','invalid'),('panel',2**22),
                       ('panel',2**25+1),('key',0),('project',['a','a'])]:
            with self.assertRaises(ValueError):
                vm.signature([[op,arg]])
        with self.assertRaises(ValueError):
            vm.expand([['case','X28-edge'],['call','loop']],{'loop':[['call','loop']]})
        with self.assertRaises(ValueError):
            vm.expand([['table','x']]+[['drop','a']]*63+[['solve']])
        with self.assertRaisesRegex(ValueError,'wrong case'):
            vm.execute([['table','X28-next'],['solve']])
        with self.assertRaisesRegex(ValueError,'one matching'):
            vm.execute([['table','X28-cover-bound'],['drop','unknown'],['solve']])
        with self.assertRaisesRegex(ValueError,'restore'):
            vm.execute([['fiber','X29-avoid'],['project',[]],['project',['N']],['separate']])

    def test_induce_replay_and_recheck(self):
        data = json.loads((atlas.ROOT/'experiments/X29/examples.json').read_text())
        self.assertEqual(vm.learn(data[:1])['defs'],{})
        with TemporaryDirectory() as tmp:
            bundle = Path(tmp)/'programs.json'
            receipt = Path(tmp)/'receipt.json'
            bundle.write_text(vm.encode(data))
            result = vm.command(str(bundle),induce=True)
            self.assertLess(result['after'],result['before'])
            self.assertEqual(result['defs']['p'],vm.library()['cut8'])
            self.assertEqual([vm.expand(c,result['defs']) for c in result['programs']],data)
            bundle.write_text(vm.encode(result))
            r = vm.command(str(bundle),index=4)
            self.assertEqual(vm.execute(data[4]),r)
            receipt.write_text(vm.encode(r))
            self.assertEqual(vm.command(str(bundle),str(receipt),index=4),dict(verified=vm.digest(r)))
            receipt.write_text(vm.encode(dict(r,value=-1)))
            with self.assertRaisesRegex(ValueError,'changed'):
                vm.command(str(bundle),str(receipt),index=4)
            for i in (-1,8,True):
                with self.assertRaises(ValueError):
                    vm.command(str(bundle),index=i)
            bundle.write_text(vm.encode(dict(result,defs={})))
            with self.assertRaisesRegex(ValueError,'unknown procedure'):
                vm.command(str(bundle),index=4)

    def test_library(self):
        with self.assertRaisesRegex(ValueError,'partial'):
            vm.command('@cut8')
        with patch.object(atlas,'records',return_value=[dict(vm.catalog()['cut8'],sha256='bad')]):
            with self.assertRaisesRegex(ValueError,'changed procedure'):
                vm.catalog()
        self.assertEqual(vm.command('@X29-transfer')['value'],10)
        self.assertEqual(vm.command('@X29-drop')['verified']['value'],'0')
        r = vm.command('@X29-collision')['verified']
        self.assertEqual((r['samples'],r['ambiguous'],r['conditional_bits']),(64,64,1.0))

    def test_unmarked_needs_generic_solver(self):
        report = dict(m=[[0,1],[1,1]],row=[1,0],col=[1,0])
        self.assertEqual(vm.price_reports([(7,report)]),[[7,1]])


if __name__=='__main__':
    unittest.main()
