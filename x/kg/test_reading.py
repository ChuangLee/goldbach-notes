"""Causal address feedback, old edges, integrity of the compact decision packet."""
from contextlib import closing
import json
from math import fsum
import sqlite3
import unittest

import address
import atlas
import kernel
import pack
import reading
import terms


class Visits(unittest.TestCase):
    def test_switch(self):
        old=dict(f=.5,g=.5)
        predictions=dict(f=dict(a=.1,b=.9),g=dict(a=.7,b=.3))
        before=address.mix(predictions,old)
        after=address.update(old,predictions,['a'],share=0)
        self.assertAlmostEqual(before['a'],.4)
        self.assertAlmostEqual(after['f'],.125)
        self.assertEqual(old,dict(f=.5,g=.5))
        self.assertEqual(address.update(old,predictions,['a'],share=1),old)
        with self.assertRaises(ValueError):
            address.update(old,predictions,['a','a'])
        self.assertAlmostEqual(address.restart(after)['g'],.6875)

    def test_unbound_mass(self):
        p=dict(a=.1,b=.9)
        self.assertEqual(address.transfer(p,{'x':1},{}),p)
        f=address.transfer(p,{'x':.8,'y':.2},{'x':['a','a','unknown']})
        self.assertAlmostEqual(f['a'],.28)
        self.assertAlmostEqual(f['b'],.72)

    def test_scope(self):
        rows={k:dict(g='x',claim='a b '+k,file=k+'.il',kv={'by':'not yet'},n=1)
              for k in ('left','right','last')}
        model=address.Readers(rows,[],{})
        p=model.predict('a b',seen=['left','unknown'])
        for side in p.values():
            self.assertEqual(set(side),{'right','last'})
            self.assertAlmostEqual(fsum(side.values()),1)
        self.assertFalse(model.predict('a b',seen=list(rows)))
        for size in range(2,150):
            out,used,skipped=address.priced(rows,rows,size)
            self.assertLessEqual(used,size)
            for card in out:
                self.assertEqual(card[-1],{'by':'not yet'})

    def test_link_cycle(self):
        links={'a':[['break','b'],['repair','c']],'b':[['repair','c']],'c':[['test','a']]}
        self.assertEqual(len(reading.related(links,['a','a'])),4)


class Packet(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.graph=atlas.connect()
        cls.data=kernel.render(cls.graph)

    @classmethod
    def tearDownClass(cls):
        cls.graph.close()

    def test_exact_fields(self):
        head,entries=kernel.parse(self.data)
        decoded={k:(v,edges) for k,v,edges in entries}
        self.assertEqual(len(entries),sum(head['counts'].values()))
        self.assertEqual(sum(map(lambda x:len(x[2]),entries)),sum(head['edges'].values()))
        for k,kind,body in self.graph.execute('select id,kind,body from node'):
            if kind not in pack.CLAIMS|{'paper'}:
                self.assertNotIn(k,decoded)
                continue
            val,edges=decoded[k]
            if kind=='paper':
                r=json.loads(body)
                self.assertEqual(val,[r['access'],r['borrow'],r['gap']])
            elif kind=='il':
                g,s,f=pack.decision(body,kind)
                self.assertEqual(val,[g,s,{a:b for a,b in f.items() if a in pack.GUARDS}])
                self.assertEqual([v for r,v in edges if r=='via'],['il:'+j for j in f.get('via','').split()])
            else:
                self.assertEqual(val,pack.decision(body,kind))
            for r,v in edges:
                self.assertIn(v,decoded)
        self.assertIn(['source','il:6fddaf'],decoded['fact:X34-wire.order'][1])
        self.assertEqual(decoded['il:8eae04'][0][2]['outcome'],'miss')
        self.assertTrue(any(k.startswith('il:') and '@' in k for k in decoded))

    def test_no_clipping(self):
        with self.assertRaises(ValueError):
            kernel.render(self.graph,len(self.data.encode())-1)
        for text in [self.data[:-1],self.data.replace('paper:', 'other:',1),
                     self.data.replace('!!','!?',1) if '!!' in self.data else self.data[1:],
                     self.data.replace('first observed marked site','first hidden site',1)]:
            with self.assertRaises(ValueError):
                kernel.parse(text)

    def test_escape(self):
        for s in ['','a\\n新\t\\\n b\r', '!!','M44 !x','M44 @','M44 \\','M44 \t','M44 逢']:
            self.assertEqual(kernel.unesc(kernel.esc(s)),s)
            v=['x',s,{'if':'u\nv','by':'A'}]
            self.assertEqual(kernel.decode_body('il',kernel.encode_body('il',v,'M44 '),'M44 '),v)

    def test_live(self):
        view=reading.expand(self.graph,['il:652a76'])
        self.assertIn('il:8eae04',view['records'])
        self.assertIn('fact:M58-cut.price',reading.expand(self.graph,['fact:M58-cut.class'])['records'])
        for size in (1400,6000):
            v=reading.spend(self.graph,'first marked site and remaining neighbors',read=['il:6fddaf','il:652a76'],budget=size)
            self.assertLessEqual(len(terms.code(v).encode())+1,size)
            self.assertIn(['fact:X34-wire.order','il:6fddaf'],v['pairs'])
            self.assertNotIn('il:6fddaf',v['il']['fresh'])
            self.assertEqual(len({r[0] for r in v['body']}),len(v['body']))
            self.assertIn(['il:652a76','settles','il:8eae04'],v['links'])


if __name__=='__main__':
    unittest.main()
