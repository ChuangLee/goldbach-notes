from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import il
import judge


class Decisions(unittest.TestCase):
    def test_incomplete_and_typed(self):
        rule=dict(path=['result'],guard=[[['sums'],'=',8]],expect=[[['wins'],'>=',3]])
        for n,w,status in ((7,None,'skip'),(8,2,'miss'),(8,3,'hit')):
            data=dict(sums=n)
            if w is not None:
                data['wins']=w
            self.assertEqual(judge.apply(dict(result=data),rule)['decision'],status)
        for data in ({},{'sums':8},{'sums':True},{'sums':8,'wins':3.0}):
            with self.assertRaises(ValueError):
                judge.apply(dict(result=data),rule)
        with self.assertRaises(ValueError):
            judge.at([4],[-1])

    def test_altered_plan(self):
        src=il.ROOT/'experiments'/'X30'
        with TemporaryDirectory() as base:
            record=Path(base)/'experiments'/'X30'
            record.mkdir(parents=True)
            (record/'judge.json').write_bytes((src/'judge.json').read_bytes())
            for name in ('plan.json','repair-plan.json','challenge.json','join-plan.json'):
                (record/name).write_bytes((src/name).read_bytes())
            (record/'join-plan.json').write_text('{}')
            with self.assertRaisesRegex(ValueError,'changed plan join-plan.json'):
                judge.audit(base,'X30',[])

    def test_audit(self):
        rows=list(il.lines(il.files([])))
        out=judge.audit(il.ROOT,'X30',rows)['results']
        self.assertEqual([k for k,v in out.items() if v['decision']=='miss'],['b99ecd'])
        self.assertEqual(sum(v['recorded'] for v in out.values()),7)
        for k,key,v in [('b99ecd','settle','changed'),('df6245','outcome','hit')]:
            bad=deepcopy(rows)
            next(r for r in bad if r['id']==k)['kv'][key]=v
            with self.assertRaises(ValueError):
                judge.audit(il.ROOT,'X30',bad)
        with self.assertRaises(ValueError):
            judge.audit(il.ROOT,'../X30',rows)


if __name__=='__main__':
    unittest.main()
