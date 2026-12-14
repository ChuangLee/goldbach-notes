"""One survey statement, multiple projections, separate search hypotheses."""
import tempfile
import unittest

import atlas
import conclusion
import memory
import prior
import pulse
import reuse


class Language(unittest.TestCase):
    def setUp(self):
        self.sheet = dict(id='s',date='2026-12-14',targets=['M54'],scope='disjoint')
        self.row = dict(id='t',relation='implied',statement='[推过] test',locator='`3',
                        map={'from':['il:123456','paper:p'],'via':'x=1−y'})

    def normalize(self,**changes):
        return conclusion.normalize(self.sheet,dict(self.row,**changes))[1]

    def test_defaults_and_old_maps(self):
        f = self.normalize(sources=['M67','il:123456'])
        self.assertEqual(f['sources'],['M67','il:123456','paper:p'])
        self.assertEqual(f['basis'],['il:123456','paper:p'])
        self.assertEqual((f['scope'],f['targets'],f['grade']),('disjoint',['M54'],'推过'))
        old = self.normalize(statement='old',map='x=1−y',sources=['paper:p'])
        self.assertIsNone(old['grade'])
        self.assertEqual(old['basis'],[])
        self.assertEqual(conclusion.compact(self.normalize(statement='new',grade='数值'))[2],'[数值] new')

    def test_bad_inputs(self):
        for changes in (dict(grade='证过'),dict(grade='报告'),dict(map=' '),dict(map={}),
                        dict(map={'from':'paper:p','via':'x'}),dict(relation='analogy'),
                        dict(map={'from':['fact:s.t'],'via':'x'}),dict(sources=[],targets=[]),
                        dict(scope=''),dict(basis=['unverified'])):
            with self.subTest(changes=changes),self.assertRaises(ValueError):
                self.normalize(**changes)

    def test_bindings_order_and_dimensions(self):
        key = conclusion.canonical
        self.assertEqual(key(['f','$x','a','$x']),key(['f','$y','a','$y']))
        self.assertNotEqual(key(['f','$x','a','$x']),key(['f','$y','a','$z']))
        self.assertNotEqual(key(['f','$x','a']),key(['f','a','$x']))
        a,b = ['mat',[[2,3]]],['mat',[[4],[5]]]
        self.assertEqual(key(['compose',a,b]),['mat',[[23]]])
        self.assertNotEqual(key(['compose',b,a]),['mat',[[23]]])
        for x in ([],False,['f',True],['mat',[]],['mat',[[True]]],['mat',[[1],[2,3]]],
                  ['compose',a,a],['f','$'],['$x','k']):
            with self.assertRaises(ValueError):
                key(x)


class RoundTrip(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.db = atlas.connect(cache=cls.tmp.name)

    @classmethod
    def tearDownClass(cls):
        cls.db.close()
        cls.tmp.cleanup()

    def test_locator_and_all_views(self):
        key = 'fact:M67-zero.basis'
        row = prior.lookup(self.db,key,1)
        fact = row['facts'][0]
        self.assertIn('paper:AB-signed',fact['sources'])
        self.assertEqual(fact['basis'],['paper:M67-ABbasis'])
        self.assertEqual(row['readings'][0]['id'],fact['basis'][0])
        state = memory.state(self.db,key)['cards'][key]
        brief = prior.brief(self.db,dict(target=key,uses=[]),1)['facts'][0]
        batch = reuse.batch(self.db,[key],1)['facts'][key]
        for record in (state,brief,batch):
            self.assertEqual(conclusion.view(fact),conclusion.view(record))
        self.assertEqual(pulse.evidence(self.db,key)[2][5:],[fact['map'],fact['basis']])
        links = prior.export(self.db)['links']
        self.assertIn((key,'map-input','paper:M67-ABbasis'),links)
        self.assertNotIn((key,'map-input','paper:AB-signed'),links)

    def test_il_two_directions(self):
        earlier = prior.lookup(self.db,'17ade5',1)
        self.assertEqual(earlier['facts'][0]['id'],'fact:M67-zero.invert')
        self.assertIn('fact:X31-unify.ternary',earlier['direct'])
        parser = atlas.il_parser()
        text = '> f = g | why:example | fact:X31-unify.xor'
        self.assertFalse(parser.check(None,parser.known(),{},candidate=text)[1])
        self.assertTrue(parser.check(None,set(),{},candidate=text)[1])
        self.assertTrue(parser.check(None,set(),{},candidate=text.split('X31')[0])[1])
        k = 'il:6c6b50'
        self.assertIn((k,'cites','fact:X31-unify.xor'),prior.export(self.db)['links'])
        self.assertEqual(prior.lookup(self.db,k)['direct'],['fact:X31-unify.xor'])
        self.assertEqual(reuse.batch(self.db,[k])['queries'][0]['direct'],['fact:X31-unify.xor'])
        claim = atlas.il_graph(self.db)['nodes']['il:19787d']['claim']
        hits = pulse.recall(claim,work='X31',db=self.db)
        self.assertIn('fact:M67-zero.invert',next(h['facts'] for h in hits if h['id']=='il:19787d'))

    def test_formula_without_text_or_graph_seeds(self):
        term = ['nonnegative',['tensor',['mat',[[0,1,0],[0,0,1],[1,-1,-1]]],'$n']]
        matches = conclusion.candidates(self.db,term)
        ids = {f['id'] for f in matches['candidates']}
        self.assertTrue({'fact:M67-zero.invert','fact:X31-unify.ternary'}<=ids)
        term[1][1][1][2][2] = 1
        self.assertFalse(ids.intersection(f['id'] for f in conclusion.candidates(self.db,term)['candidates']))
        with self.assertRaisesRegex(ValueError,'no form'):
            conclusion.candidates(self.db,'fact:M67-zero.basis')

    def test_matching_terms_do_not_cross_scopes(self):
        x,y = 'fact:X25-rectangle.cycle','fact:X26-weave.cycle'
        r = prior.lookup(self.db,x)
        other = next(f for f in r['candidates'] if f['id']==y)
        self.assertNotEqual(other['scope'],r['facts'][0]['scope'])
        self.assertNotIn(y,r['direct'])
        self.assertFalse(self.db.execute('select 1 from edge where a=? and b=?',(x,y)).fetchone())
        self.assertNotIn(y,reuse.batch(self.db,[x])['facts'])

    def test_correction_keeps_history_and_redirects_live_views(self):
        old,new = 'fact:X25-rectangle.cycle','fact:X31-unify.slope'
        self.db.execute('savepoint correction')
        try:
            self.db.execute("insert into edge values(?,'supersedes',?)",(new,old))
            self.assertEqual(prior.lookup(self.db,old,1)['facts'][0]['superseded_by'],[new])
            self.assertEqual(prior.brief(self.db,dict(target=old,uses=[]),1)['facts'][0]['id'],new)
            self.assertNotIn(old,reuse.batch(self.db,[old])['facts'])
            self.assertNotIn(old,{x['id'] for x in conclusion.candidates(self.db,'fact:X26-weave.cycle')['candidates']})
        finally:
            self.db.execute('rollback to correction')
            self.db.execute('release correction')


if __name__=='__main__':
    unittest.main()
