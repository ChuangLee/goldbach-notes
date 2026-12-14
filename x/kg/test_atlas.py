"""Offline regression tests on checked-in claims and formal grid fixtures."""
import tempfile
import unittest
from collections import Counter
from pathlib import Path
from unittest.mock import patch

import atlas
from logic import Context, EGraph, closure
from research import audit, band, bridges, plan, portfolio, record


class Logic(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = atlas.dataset()

    def ctx(self,**opts):
        return Context(*self.data,**opts)

    def test_retract(self):
        a,b = self.ctx(), self.ctx(drop=['abc'])
        self.assertEqual(a.active()-b.active(), {'abc','N06'})
        self.assertIn('F24',b.active())
        self.assertNotIn('rev:GRH',self.ctx(worlds=['W0']).active())

    def test_singleton_not_all(self):
        for n,hit in [(4,False),(10,True),(98,False),(100,True)]:
            c = self.ctx(n=n,assume=['near-fixed'])
            self.assertEqual('G18' in c.active(), hit)
            self.assertEqual('gb' in c.active(),hit)
            self.assertNotIn('G00',c.active())
        with self.assertRaises(ValueError):
            self.ctx(n=98,assume=['mod3'])
        with self.assertRaises(ValueError):
            self.ctx(n=99)

    def test_conflicts(self):
        self.assertTrue(self.ctx(worlds=['W3','W4']).conflicts)
        self.assertTrue(self.ctx(worlds=['W4','W6'],assume=['large-window']).conflicts)
        self.assertFalse(self.ctx(worlds=['W4','W6']).conflicts)
        self.assertEqual(self.ctx(worlds=['W4']).missing('G18'),[])

    def test_alternative_and_direction(self):
        c = self.ctx(assume=['b1','b3','a1','a3','large-coprime'],drop=['a3'])
        self.assertIn('G12',c.active())
        self.assertNotIn('G10',c.active())
        self.assertEqual(c.separate('G12','G10'),[[]])
        self.assertEqual(c.separate('G10','G12'),[])
        self.assertEqual(len(self.ctx().missing('G12')),2)

    def test_aliases_dont_prove(self):
        self.assertEqual(closure([('a',['b']),('b',['a'])],[])['a'],[])
        self.assertNotIn('gb', self.ctx().active())
        g = EGraph([('x','y'),(['f','x'],'z'),(['f','y'],'t')])
        self.assertTrue(any('z' in group and 't' in group for group in g.classes()))

    def test_surviving_cuts(self):
        c = self.ctx()
        cuts = self.data[2]
        k = max(t[0] for t in cuts)
        self.assertEqual(k, atlas.obj("x/rev/summary.json")["round"])
        expected = {frozenset(t[1]) for t in cuts if t[0]==k}
        actual = {frozenset(x[2:] for x in s if x.startswith('o:')) for s in c.labels['rev:R0']}
        self.assertEqual(expected,actual)
        self.assertIn({'o:OL4','o:MLB','c:WZ3'}, c.labels['rev:R0'])
        c = self.ctx(assume=['o:OL4','o:MLB'])
        self.assertNotIn('rev:R0', c.active())
        self.assertIn(frozenset(['c:WZ3']), c.missing('rev:R0'))

    def test_route_coverage(self):
        cards = atlas.records('x/ideas/index.jsonl')
        self.assertEqual(set(self.data[0]['instance_routes']),
                         {c['id'] for c in cards if any(e['relation']=='足以' and
                                                       e['to']=='G00' for e in c['edges'])})

    def test_cover_scope(self):
        c = self.ctx()
        self.assertEqual(set(c.missing('rev:CV16')),
                         {frozenset(['o:CVmix']), frozenset(['o:CVoff','o:CVsize'])})
        for label in ('o:CVsize','o:CVoff','c:CH2','c:ABCo','k:ZD'):
            self.assertNotIn('rev:R0', self.ctx(assume=[label]).active())
        for facts in (['o:CVmix'], ['o:CVsize','o:CVoff']):
            self.assertIn('rev:R0', self.ctx(assume=facts).active())
        self.assertIn('gb',self.ctx(assume=['shared-reference','nested-margins',
                                           'locked-budget','rough-N']).active())


class Graph(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.db = atlas.connect(cache=cls.tmp.name)

    @classmethod
    def tearDownClass(cls):
        cls.db.close()
        cls.tmp.cleanup()

    def test_hash_refresh(self):
        with tempfile.TemporaryDirectory() as tmp:
            atlas.connect(cache=tmp).close()
            with patch('atlas.digest',return_value='new'):
                db = atlas.connect(cache=tmp)
                self.assertEqual(atlas.stats(db)['hash'],'new')
                db.close()

    def test_staging_during_rebuild(self):
        def build(db,key):
            db.execute('create table meta(hash text)')
            db.execute('insert into meta values(?)',(key,))
            db.commit()

        with tempfile.TemporaryDirectory() as tmp, patch('atlas.populate',side_effect=build) as p:
            with patch('atlas.digest',side_effect=['a','b','b','b']):
                db = atlas.connect(cache=tmp)
                self.assertEqual(db.execute('select hash from meta').fetchone(),('b',))
                db.close()
            self.assertEqual(p.call_count,2)
            with patch('atlas.digest',side_effect=['c','d','d','e']):
                with self.assertRaisesRegex(ValueError,'两次构建'):
                    atlas.connect(cache=tmp)
            with patch('atlas.digest',return_value='b'):
                atlas.connect(cache=tmp).close()
            self.assertEqual(p.call_count,4)
            self.assertEqual([f.name for f in Path(tmp).iterdir()],['atlas.db'])

    def test_namespaces_and_paths(self):
        ids = {x for x, in self.db.execute('select id from node')}
        self.assertTrue({'C6','cut:C6','N05','src:N5','M10','src:M10','X05'}<=ids)
        self.assertEqual(self.db.execute('pragma integrity_check').fetchone()[0],'ok')
        self.assertEqual(atlas.retrieve(self.db,'G18',1,2)[0]['id'],'G18')
        self.assertIn('G18',{x['id'] for x in atlas.retrieve(self.db,'模三 六步',6,2)})
        self.assertTrue(any(len(x['via'])>1 for x in atlas.retrieve(self.db,'F25',8,2)))
        self.assertEqual(atlas.retrieve(self.db,'',2,2),[])

    def test_related_is_not_a_rule(self):
        edges = set(self.db.execute("select a,rel,b from edge"))
        self.assertIn(('rev:ZD','related','rev:R0'), edges)
        self.assertNotIn(('rev:ZD','parent','rev:R0'), edges)
        self.assertIn(('coord:X16','evidence','il:418fda'), edges)
        self.assertIn(('bus:196','claim','X16'), edges)
        path = self.db.execute("select path from node where id='bus:196'").fetchone()[0]
        n = int(path.split('#L')[1])
        self.assertTrue(atlas.read("x/bus.jsonl").splitlines()[n-1].startswith("[196,"))

    def test_x17_reply_and_routes(self):
        edges = set(self.db.execute("select a,rel,b from edge"))
        self.assertIn(('il:bc096a','replies_to','il:5aaa27'), edges)
        self.assertNotIn(('il:bc096a','settles','il:5aaa27'), edges)
        self.assertIn(('X17','related','rev:HCsign'), edges)
        self.assertIn(('X17','detail','kg:research-gram-X17'), edges)
        cuts = atlas.records("x/rev/cuts.jsonl")
        row = lambda rnd: {tuple(c[1]) for c in cuts if c[0]==rnd}
        self.assertEqual(row(14),row(13) | {("HCenergy",),("HCexcess",)})

    def test_x18_audits_required(self):
        cuts = atlas.records("x/rev/cuts.jsonl")
        paths = lambda rnd: {frozenset(c[1]) for c in cuts if c[0]==rnd}
        new = {frozenset(["SHY","SHmid"]),frozenset(["SHJ","SHmid","SHcorner"])}
        self.assertEqual(paths(16),paths(15) | new)
        self.assertEqual(paths(16)-paths(15),new)

    def test_x19_separate_tail_and_endpoint(self):
        paths = lambda rnd: {frozenset(c[1]) for c in atlas.records("x/rev/cuts.jsonl")
                             if c[0] == rnd}
        new = {frozenset(["EVcenter","EVtwo","EVhigh"]),
               frozenset(["EVcenter","EVtail","EVtwo","EVeach"]),
               frozenset(["EVcenter","EVtail","EVcap","EVratio","EVbias"]),
               frozenset(["EVcenter","EVtail","EVvalues"])}
        self.assertEqual(paths(17),paths(16) | new)
        self.assertEqual(paths(17)-paths(16),new)
        edges = set(self.db.execute("select a,rel,b from edge"))
        self.assertIn(('X19','detail','kg:research-even-bounds'), edges)
        self.assertIn(('X19','related','rev:EVbox'), edges)

    def test_mark_paths_keep_independent_premises(self):
        paths = lambda rnd: {frozenset(c[1]) for c in atlas.records("x/rev/cuts.jsonl")
                             if c[0] == rnd}
        added = {frozenset(keys.split()) for keys in (
            'MKcenter MKan7 MKtri', 'MKlambda MKan7 MKmove',
            'MKcenter MKupper MKan7 MKcost7', 'MKcenter MKupper MKan1 MKcost1',
            'MKcenter MKupper MKan7 MKper MKtail',
            'MKcenter MKupper MKanchor MKabs',
            'MKcenter MKupper MKanchor MKlinear MKtail',
            'MKcenter MKflat MKmacro MKonebox MKtail')}
        self.assertEqual(paths(18),paths(17) | added)
        graph = atlas.source_map(self.db,'rev:MK20')
        self.assertEqual({frozenset(k[4:] for k in route) for route in graph['missing_routes']},
                         added)
        self.assertFalse(graph['without_paper'])
        hit = graph['evidence']['rev:MKan7']
        self.assertIn(dict(paper='paper:K1-v4',role='lead'),hit)
        self.assertEqual(graph['papers']['paper:K1-v4']['access'],'secondary')
        self.assertFalse(Context(*atlas.dataset()).why('rev:MK20')['active'])

    def test_source_map_for_control(self):
        report = atlas.source_map(self.db,'rev:MKjump')
        self.assertEqual(report['missing_routes'],[])
        self.assertIn(dict(paper='paper:Reichardt-A',role='countermodel'),
                      report['evidence']['rev:MKjump'])
        with self.assertRaises(ValueError):
            atlas.source_map(self.db,'rev:missing-X20')

    def test_r19_crosscheck_does_not_add_a_sufficient_route(self):
        tree=atlas.dataset()[1]
        self.assertEqual(tree['RAT']['kind'],'A')
        for key in ('RAT19','HLCN','ZP'):
            self.assertEqual(tree[key]['st'],'n')
        self.assertIn(('rev:RAT19','related','rev:RAT'),
                      set(self.db.execute("select a,rel,b from edge")))

    def test_il_handoff(self):
        graph = atlas.il_graph()
        ids = {x for x, in self.db.execute("select id from node where kind='il'")}
        self.assertEqual(ids, set(graph["nodes"]))
        links = {tuple(e) for e in graph["edges"] if e[1] in
                 ("settles", "defined_by", "inspired_by")}
        self.assertTrue(links <= set(self.db.execute("select a,rel,b from edge")))
        self.assertTrue(all(a != b for a, _, b in links))

    def test_ports(self):
        pairs = {(e['src'],e['dst']) for e in bridges(self.db)}
        self.assertTrue({('F29','G16'),('F25','F29'),('F13','G16')}<=pairs)
        self.assertNotIn(('F25','F13'),pairs)

    def test_log(self):
        with tempfile.TemporaryDirectory() as tmp, patch('research.HOME',Path(tmp)):
            event = dict(id='walk',event='reopen',evidence='bus:150',reason='same')
            with self.assertRaises(ValueError):
                record(self.db,event)
            event.update(evidence='X05',reason='new tool')
            self.assertEqual(record(self.db,event)['state'],'open')
        self.assertEqual(portfolio()['walk']['state'],'parked')
        self.assertNotIn('walk',{t['id'] for t in plan(10)['next']})
        self.assertGreaterEqual(len({t['lane'] for t in plan(3)['next']}),3)

    def test_panel(self):
        a = audit()
        self.assertTrue(a['caps'] and all(t['consistent'] for t in a['caps']))
        self.assertEqual([len(x['selected']) for x in [a['panel']]+a['joint']],[4,12,21])
        self.assertEqual(len(set(a['collision'].values())),1)
        self.assertNotEqual(a['joint'][0]['classes'],a['panel']['classes'])

    def test_single_fault(self):
        from research import transfer
        t = transfer(['OL4','WZ3','MLB'])
        self.assertFalse(t['16384|0.1']['single']['MLB'])
        self.assertTrue(t['16384|0.3']['single']['MLB'])
        self.assertTrue(all(not v['all_true'] for v in t.values()))
        with self.assertRaises(ValueError):
            transfer(['MLB','MLB'])

    def test_general_response(self):
        from research import response
        for t in (136,138):
            a = band([1,11,41,51],5,3,7,2,t)
            b = response([1,11,41,51],[7,9,11],5,[3],t)
            self.assertEqual((a['locked'],a['dimension']),(b['locked'],b['dimension']))
        price = response(range(6),[1,3,6],1,[3],6)
        self.assertTrue(price['locked'])
        self.assertEqual(price['prices'][1],'1/3')
        self.assertIn('l1',price['dual'])
        for cols,qs in [([1,3,6],[3]),([1,3,5,6],[3,5])]:
            resp = response(range(6),cols,1,qs,8)
            self.assertLessEqual(resp['column_rank'],len(cols)-2)
            change = resp['change']
            for proj in (lambda p,s:p, lambda p,s:s, lambda p,s:p+s):
                sums = Counter()
                for p,s,w in change:
                    sums[proj(p,s)] += w
                self.assertFalse(any(sums.values()))
            self.assertGreater(sum(w for p,s,w in change for q in qs if p+q*s==8),0)

    def test_symbolic_switch(self):
        args = ([1,11,41,51],5,3,7,2)
        self.assertEqual(band([1,11,31],5,3,7,2,136)['dimension'],0)
        self.assertTrue(band(*args,138)['locked'])
        move = band(*args,136)
        self.assertEqual(move['dimension'],1)
        self.assertEqual(len(move['change']),8)
        for proj in (lambda i,j:i, lambda i,j:j, lambda i,j:i+5*j):
            sums = Counter()
            for i,j,w in move['change']:
                sums[proj(i,j)] += w
            self.assertFalse(any(sums.values()))
        self.assertGreater(sum(w for i,j,w in move['change'] if i+15*j==136),0)


if __name__ == '__main__':
    unittest.main()
