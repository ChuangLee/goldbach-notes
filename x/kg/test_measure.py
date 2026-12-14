"""Small constructed graphs and local artifact checks; no experiment is executed."""
from hashlib import sha256
import json
from pathlib import Path
import sqlite3
import tempfile
import unittest

import growth
import measure


class Gallery(unittest.TestCase):
    def setUp(self):
        self.db=sqlite3.connect(':memory:')
        self.addCleanup(self.db.close)
        self.db.executescript('create table node(id,kind,body);create table edge(a,rel,b);')

    def node(self,key,prev=(),**extra):
        steps=[dict(kind='test',move='m',guard='g',**{'from':p}) for p in prev]
        data=dict(steps=steps,statement=key,relation='local',sources=['fixture'],scope='finite',
                  locator='sample',**extra)
        self.db.execute("insert into node values(?, 'knowledge',?)",(key,json.dumps(data)))

    def test_long_chain_and_limit(self):
        self.node('0')
        for n in range(1,70):self.node(str(n),[str(n-1)])
        self.assertEqual(growth.explore(self.db,'0')['reached'],16)
        out=growth.explore(self.db,'0','69')
        self.assertEqual((69,1,'found'),(out['distance'],out['shortest'],out['status']))
        self.assertEqual(len(out['paths'][0]['steps']),69)
        cut=growth.explore(self.db,'0','69',16)
        self.assertEqual(([],69,'depth_limit'),(cut['paths'],cut['distance'],cut['status']))
        self.assertEqual(growth.explore(self.db,'69','0')['status'],'unreachable')
        self.assertEqual(growth.origins(self.db,'69')['origins'],[dict(seed='0',distance=69,shortest=1)])
        self.assertEqual(growth.origins(self.db,'69',16)['within_depth'],0)

    def test_parallel_corridors(self):
        self.node('s')
        self.node('a',['s','c'])
        self.node('b',['s'])
        self.node('c',['a','b'])
        self.node('d',['c'])
        self.node('e',['c'])
        self.node('f',['e','d'])
        self.node('g',['f'])
        out=growth.explore(self.db,'s','g')
        self.assertEqual((4,['c','f']),(out['shortest'],out['shared_shortest']))
        self.assertEqual(growth.origins(self.db,'g')['origins'][0]['shortest'],4)
        self.db.execute("insert into edge values ('s','supersedes','b')")
        other=growth.explore(self.db,'s','g')
        self.assertEqual((2,['a','c','f']),(other['shortest'],other['shared_shortest']))
        with self.assertRaises(ValueError):growth.origins(self.db,'b')

    def test_no_root_cycle_and_identity(self):
        self.node('a',['b'])
        self.node('b',['a'])
        self.assertEqual(growth.origins(self.db,'b')['roots'],0)
        out=growth.explore(self.db,'a','a')
        self.assertEqual((0,1,[]),(out['distance'],out['shortest'],out['paths'][0]['steps']))

    def test_two_to_the_sixtieth_paths(self):
        self.node('s')
        prev=['s']
        for i in range(60):
            layer=[str(i)+'a',str(i)+'b']
            for k in layer:self.node(k,prev)
            prev=layer
        self.node('z',prev)
        out=growth.explore(self.db,'s','z')
        self.assertEqual((2**60,[]),(out['shortest'],out['shared_shortest']))

    def fixtures(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root=Path(tmp.name)
        file='experiments/M1/result.json'
        (root/file).parent.mkdir(parents=True)
        raw=b'{"scan":[9,5,true]}'
        (root/file).write_bytes(raw)
        row=dict(metric='bits',target={'z':2162},domain={'table':'chosen'},
                 file=file,sha256=sha256(raw).hexdigest(),at=['scan',0],value=9)
        return root,row

    def test_scalar_and_safety(self):
        root,r=self.fixtures()
        self.assertEqual(r,measure.check(r,root))
        for bad in (dict(file='../result.json'),dict(file='/tmp/secret.json'),dict(file='experiments/M1/../result.json'),
                    dict(sha256='0'*64),dict(at=['scan',2],value=1),dict(at=['scan',True]),
                    dict(at=['scan',-1]),dict(at=['scan',8]),dict(at=['scan','0']),dict(at=['lost']),
                    dict(at=['scan',1]),dict(value=9.0),dict(domain={}),dict(target={'z':[]}),
                    dict(metric=''),dict(value=float('inf'))):
            with self.subTest(bad=bad), self.assertRaises(ValueError):measure.check(dict(r,**bad),root)
        (root/'experiments/M1/other.json').symlink_to('result.json')
        with self.assertRaises(ValueError):measure.check(dict(r,file='experiments/M1/other.json'),root)

    def test_scope_and_artifact_drift(self):
        root,r=self.fixtures()
        self.node('a',measure=r)
        b=dict(r,at=['scan',1],value=5)
        self.node('b',measure=b)
        self.node('c',measure=dict(b,target={'z':987}))
        self.node('d',measure=dict(b,domain={'table':'fixed'}))
        self.node('e',measure=dict(b,metric='primes'))
        self.node('f',measure=dict(b,domain={'table':'chosen','cap':1}))
        self.node('g')
        self.assertEqual(measure.audit(self.db,root)['verified'],6)
        for k,status in zip('bcdef',['matched','different_target','different_domain',
                                     'different_metric','different_domain']):
            test=measure.compare(self.db,'a',k,root)
            self.assertEqual((status,-4 if k=='b' else None),(test['status'],test['delta']))
        self.db.execute("insert into edge values('d','supersedes','b')")
        for k in ['b','g','absent']:
            with self.assertRaises(ValueError):measure.compare(self.db,'a',k,root)
        (root/r['file']).write_bytes(b'{"scan":[9, 5,true]}')
        with self.assertRaisesRegex(ValueError,'changed experiment'):measure.audit(self.db,root)


if __name__=='__main__':unittest.main()
