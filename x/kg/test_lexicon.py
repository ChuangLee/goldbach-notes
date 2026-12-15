"""One-pass dictionaries. Every selected claim and link must round trip."""
from contextlib import closing
import importlib.util
import json
import unittest

import atlas
import kernel
import lexicon
import terms


class Lexicon(unittest.TestCase):
    def test_ordinals(self):
        raw='>0 il: A\n0> claim\n1@bets.il:3x !dup\n>2 il: B\n2?8 more\n>3 fact:M.\ny nl exact\n'
        packed=lexicon.ordinals(raw)
        self.assertTrue(packed.startswith('>0 il: A\n> claim\n@bets.il:3x !dup'))
        self.assertEqual(raw,lexicon.ordinals(packed,True))
        with self.assertRaises(ValueError):
            lexicon.ordinals(raw.replace('0> claim','2> claim'))
        with self.assertRaises(ValueError):
            lexicon.ordinals(raw.replace('0> claim','0>2 il: y'))

    def test_run_fields(self):
        codes=lexicon.addresses()
        roles=codes[0]
        fields=''.join(r+str(k) for r in roles for k in (0,1,99,999,1000,1003,1999,2000,3001))
        src='0~ value\tN268435456\n1+8 b\t@'+fields+'\n2x text\t@\n'
        a=lexicon.recode(src)
        b='\n'.join(h+v+lexicon.run_field(t) for h,v,t in map(lexicon.split,a.split('\n')))
        self.assertNotEqual(a,b)
        self.assertEqual(a,lexicon.unrun(b,[0]))
        self.assertNotEqual(a,lexicon.unrun(b,[]))
        self.assertEqual(src,lexicon.recode(lexicon.unrun(b,[0]),True))

    def test_addresses(self):
        roles=sorted(kernel.STEPS.values())
        fields=''.join(r+str(k) for r in roles for k in [0,13,392,999,1000,1786,2000,3210,3999])
        raw='>0 il: M7\n0+8 word\t@'+fields+'\n1~ abc\t@@\t@\n2?9 c\t@\n'
        b=lexicon.recode(raw)
        self.assertNotEqual(b,raw)
        self.assertEqual(lexicon.recode(b,True),raw)
        for row,inverse in [('1a xxx\t@a4000',False),('2~ xxx\t@S1',True)]:
            with self.assertRaises(ValueError):
                lexicon.recode(row,inverse)

    def test_wide(self):
        # One literal field can contain small and large targets. Adjacent
        # fields still use short addresses and three-digit runs.
        raw='0x hi\t@a4a3333d4000d17000\n1d ok\t@a4a3333d16d999\n'
        encoded=lexicon.recode(raw,wide=True)
        self.assertEqual(encoded.splitlines()[0],raw.splitlines()[0])
        self.assertNotEqual(encoded.splitlines()[1],raw.splitlines()[1])
        run='\n'.join(a+v+lexicon.run_field(b)
                      for a,v,b in map(lexicon.split,encoded.split('\n')))
        self.assertEqual(raw,lexicon.recode(lexicon.unrun(run,[]),True,wide=True))
        if importlib.util.find_spec('tiktoken'):
            for runs in (True,False):
                packed=lexicon.train(raw,lexicon.encoder(),edges=True,runs=runs)
                self.assertIn('wide_edges',lexicon.sections(packed)[0])
                self.assertEqual(raw,lexicon.expand(packed))

    def test_handwritten(self):
        from hashlib import sha256
        v='exact 123 & 阅读。\n'
        meta=dict(format='mind-dict/1',size=2,width=1,sha256=sha256(v.encode()).hexdigest())
        encoded='!'+terms.code(meta)+'\nÄexact 123\nβ阅读。\nÄ & β\n'
        self.assertEqual(lexicon.expand(encoded),v)
        self.assertEqual(lexicon.expand(lexicon.prefix(encoded,1)),v)
        self.assertEqual(lexicon.prefix(encoded,0),v)
        for z in [encoded[:-1],encoded.replace('Äexact','Äβ'),encoded.replace('β阅读','Ä阅读'),
                  encoded.replace('exact','extra'),encoded[1:]]:
            with self.assertRaises(ValueError):
                lexicon.expand(z)

    @unittest.skipUnless(importlib.util.find_spec('tiktoken'),'optional o200k tokenizer')
    def test_adaptive(self):
        tok=lexicon.encoder()
        cost=lambda v:len(tok.encode_ordinary(v))
        with closing(atlas.connect()) as db:
            raw=kernel.render(db)
        protected=lexicon.train(raw,tok,protect=True,edges=True)
        short=lexicon.train(raw,tok,protect=True,edges=True,runs=True,pairs=True,implicit=True)
        self.assertEqual(lexicon.expand(short),raw)
        self.assertLess(cost(short),cost(protected))
        info,table,visible=lexicon.sections(short)
        self.assertNotEqual(visible,lexicon.sections(short,restore=False)[2])
        for k in (0,len(table)//2,len(table)):
            self.assertEqual(lexicon.expand(lexicon.prefix(short,k)),raw)
        for old,new in zip(lexicon.segments(raw.split('\n'),True),lexicon.segments(visible.split('\n'),True)):
            self.assertEqual(old[0].split('\t',1)[0],new[0].split('\t',1)[0])
        self.assertEqual(kernel.parse(raw),kernel.parse(protected))
        self.assertLess(cost(protected),cost(raw))
        self.assertEqual(lexicon.fit(raw,tok,cost(raw)),raw)
        target=cost(protected)+200
        p=lexicon.fit(raw,tok,target,protect=True)
        self.assertLessEqual(cost(p),target)
        self.assertEqual(lexicon.expand(p),raw)
        meta,table,body=lexicon.sections(p)
        self.assertEqual(meta['size'],len(table))
        active=False
        for source,new in zip(raw.split('\n'),body.split('\n')):
            if source.startswith('>'):
                name=source.split()[1]
                active=name.startswith(('il:','fact:'))
            if active:
                self.assertEqual(new.split('\t')[0],source.split('\t')[0])
        with self.assertRaises(ValueError):
            lexicon.fit('nothing\n',tok,1,budget=1)


if __name__=='__main__':
    unittest.main()
