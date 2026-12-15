"""Cross-cut checks. Rerun on the actual graph, without pinning its current size."""
import json
import unittest

import atlas
import higher
import horizon
import kernel
import lexicon
import memory
import opening
import reading
import terms


class Opening(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.db=atlas.connect()

    @classmethod
    def tearDownClass(cls):
        cls.db.close()

    def test_open_without_query(self):
        a=opening.render(self.db,32000,0)
        self.assertEqual(a,opening.render(self.db,32000,0))
        self.assertLessEqual(len(a.encode()),32000)
        self.assertIn('\nrev:R0 ',a)
        self.assertIn('\nworld:MF ',a)
        self.assertIn('\nterm:branches ',a)
        self.assertNotEqual(a.splitlines()[1:],opening.render(self.db,32000,1).splitlines()[1:])
        large=opening.render(self.db,96000,0)
        self.assertIn(' excerpt L',large)
        self.assertIn('\nmethod:',large)
        self.assertIn('\nterm:root ',large)
        # A previously seen address does not spend another body.
        k=next(s.split()[0] for s in large.splitlines() if s.startswith('method:'))
        self.assertNotIn('\n'+k+' ',opening.render(self.db,96000,0,[k]))
        for budget,exclude in [(10,[]),(32000,['not-an-id'])]:
            with self.assertRaises(ValueError):
                opening.render(self.db,budget,0,exclude)

    def test_old_decisions(self):
        follow=opening.companions(self.db)
        self.assertIn(['rev:MRrow','reconsider','term:turn-rank'],reading.related(follow,['rev:MRrow']))
        self.assertFalse(reading.related(follow,['term:turn-rank']))
        v=horizon.history([[8,'B','res','M1',None],[10,'B','res','review/B',None],
                           [11,'A','res','X2',None],[12,'B','claim','X2',None],
                           [13,'B','res','M1',None],[14,'B','res','X3',None],[16,'B','res','X3',None]])
        self.assertEqual(v,dict(review=10,after=['X3']))
        self.assertEqual(horizon.owner('proc:M66-signed',''),'M66')
        self.assertEqual(horizon.owner('term:t','x/kg/terms/X42.jsonl#L20'),'X42')
        self.assertEqual(horizon.owner('fn:op','experiments/M39/read.py'),'M39')
        self.assertIn('replay',terms.code(memory.state(self.db,'proc:M66-signed')))
        self.assertIn('tool:X37-open',terms.code(memory.state(self.db,'tool:X37-open')))

    def test_replay(self):
        def run(k):
            return terms.evaluate(self.db,'term:'+k)['value']
        self.assertEqual(run('move38')['at']['262346/13'],17)
        self.assertEqual(run('forecast38')['cost']['addresses'],48)
        self.assertEqual(run('exchange')['after'],0)
        self.assertEqual(run('glue40')['minimal'],[['x']])
        self.assertEqual(higher.width(run('fork40')),2)
        self.assertEqual(run('meet-seven')['minimal'],[[k] for k in sorted(run('center42')['ports'])])
        self.assertEqual(run('meet-eight')['minimal'],[[]])
        ids=['term:'+s for s in ['base42','center42','shift42']]
        reports=higher.scan(self.db,ids)
        self.assertEqual([reports[k]['rho'] for k in ids],[4,8,4])
        with self.assertRaises(ValueError):
            higher.scan(self.db,['term:move38'])

    def test_paper_scope(self):
        full=kernel.parse(kernel.render(self.db))[1]
        for choice in ('primary','text','none'):
            body=kernel.render(self.db,papers=choice)
            meta,rows=kernel.parse(body)
            self.assertEqual(meta['papers'],choice)
            inside={k for k,v,_ in full if not k.startswith('paper:') or v[0] in kernel.PAPERS[choice]}
            expected=[[k,v,[[r,a] for r,a in links if a in inside]] for k,v,links in full if k in inside]
            self.assertEqual(rows,expected)
            with self.assertRaises(ValueError):
                kernel.parse(body.replace('"papers":"'+choice+'"','"papers":"all"',1))
        with self.assertRaises(ValueError):
            kernel.render(self.db,papers='missing')
        p='>0 il: A\n'*4200
        self.assertTrue(lexicon.short_edges(p+'k body\t@a3999\n'))
        self.assertFalse(lexicon.short_edges(p+'k body\t@a4000\n'))


if __name__=='__main__':
    unittest.main()
