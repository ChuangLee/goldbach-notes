from contextlib import closing
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory
import unittest

import atlas
import fibers
import pulse


def panel(name):
    return json.loads((fibers.ROOT/'x/kg/fibers'/(name+'.json')).read_text())


class Fibers(unittest.TestCase):
    def test_replay(self):
        for key,size in [('M61-corners',4),('X27-clash',None),('M64-five',5),('M64-six',6)]:
            p = panel(key)
            fibers.check_sources(p)
            r = fibers.inspect(p,minimum=True)
            self.assertEqual(r['minimum']['size'],size)
            self.assertEqual(bool(r['witness']),size is None)
        p = panel('M64-six')
        r = fibers.inspect(p,at='54',minimum=True)
        self.assertEqual(r['values'],[2]*6)
        self.assertEqual(r['minimum']['size'],6)
        for i in range(6):
            reads = p['reads'][:i]+p['reads'][i+1:]
            b = fibers.inspect(p,only=reads,at='54')['witness']
            self.assertEqual((b['one'],b['labels'],b['changed']),('54',[1,0],[p['reads'][i]]))
        self.assertEqual(fibers.inspect(p,mix=[1,2,-1,-1,2,-2],mod=10)['ambiguous'],0)
        self.assertEqual(fibers.inspect(p,only=[])['conditional_bits'],1)
        self.assertEqual(fibers.inspect(p,only=[],at='54')['witness']['one'],'54')

    def test_separate_sums_margins_joint(self):
        d = fibers.inspect(panel('M64-six'))['contrast']
        self.assertTrue(d['same_sums'])
        self.assertFalse(d['same_margins'])
        self.assertIsNone(d['additive_lower'])
        w = fibers.inspect(panel('M64-32768'),minimum=True)
        self.assertEqual(w['contrast'],dict(n=9,targets=[12,4],same_sums=True,
                                              same_margins=True,same_joint=False,additive_lower='4/9'))
        self.assertEqual(len(w['minimum']['sets']),4)
        self.assertEqual(w['minimum']['size'],2)
        q = panel('M64-132272')
        self.assertEqual(fibers.inspect(q)['contrast']['additive_lower'],'7/12')
        self.assertTrue(fibers.inspect(q,only=['T3'])['contrast']['same_joint'])
        self.assertNotIn('contrast',fibers.inspect(q,at=q['rows'][0][0]))
        for key,targets,err in [('real',[50,7],'43/68'),('rolled',[3,1],'1/3')]:
            d = fibers.inspect(panel('M64-'+key))['contrast']
            self.assertEqual((d['targets'],d['additive_lower']),(targets,err))

    def test_exhaustive(self):
        rng = Random(64)
        p = panel('X27-clash')
        for _ in range(70):
            n = rng.randint(1,7)
            p['reads'] = list('abcdefg')[:n]
            p['rows'] = [[str(i),rng.randrange(3),[rng.randrange(2) for _ in range(n)]]
                         for i in range(rng.randint(1,12))]
            for at in [None,'0']:
                def enough(pos):
                    return all(a==b or any(x[j]!=y[j] for j in pos)
                               for i,a,x in p['rows'] if i==at or at is None for _,b,y in p['rows'])
                sols = []
                for k in range(n+1):
                    sols = [tuple(p['reads'][j] for j in c) for c in combinations(range(n),k) if enough(c)]
                    if sols:
                        break
                got = fibers.inspect(p,at=at,minimum=True)['minimum']
                self.assertEqual(set(map(tuple,got['sets'])),set(sols))
                self.assertEqual(got['size'],len(sols[0]) if sols else None)

    def test_role_pins_explicit_table_and_certificate(self):
        with closing(atlas.connect()) as db:
            v = pulse.frame(db,'support-price','opponent',4096)
            self.assertIn('case:M64-real',v['cards'])
            self.assertIn('fiber:M64-real',v['cards'])
            self.assertIn('python3 x/kg fibers M64-real',pulse.encode(v))
            self.assertLessEqual(len(pulse.encode(v).encode())+1,4096)
            self.assertEqual(fibers.query(db,'fiber:M64-real')['contrast']['targets'],[50,7])

    def test_invalid_and_changed(self):
        p = panel('M64-five')
        for fields in [dict(reads=['a','a']),dict(rows=[]),dict(contrast=[['54'],[]]),
                       dict(rows=p['rows'][:1]*2),dict(contrast=[['missing'],['54']])]:
            with self.assertRaises(ValueError):
                fibers.inspect(dict(p,**fields))
        for opt in [dict(mix=[1]),dict(mod=1),dict(only=['z']),dict(only=p['reads']*2),
                    dict(at='-1'),dict(mod=2,minimum=True)]:
            with self.assertRaises(ValueError):
                fibers.inspect(p,**opt)
        with TemporaryDirectory() as d:
            base = Path(d)
            path = 'experiments/M64/data.json'
            p['sources'] = {path:sha256(b'[]').hexdigest()}
            with self.assertRaises(ValueError):
                fibers.check_sources(p,base)
            f = base/path
            f.parent.mkdir(parents=True)
            f.write_bytes(b'[]')
            fibers.check_sources(p,base)
            f.write_bytes(b'{}')
            with self.assertRaises(ValueError):
                fibers.check_sources(p,base)
