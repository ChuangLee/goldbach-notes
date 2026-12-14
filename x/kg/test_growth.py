"""Path and source invariants without access to the network."""
import json
import sqlite3
import tempfile
import unittest

import atlas
import growth
import prior


class Growth(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp=tempfile.TemporaryDirectory()
        cls.db=atlas.connect(cache=cls.tmp.name)

    @classmethod
    def tearDownClass(cls):
        cls.db.close()
        cls.tmp.cleanup()

    def test_from_a_previous_experiment(self):
        target='fact:X24-return.skip'
        path=growth.explore(self.db,'M55',target)['paths'][0]['steps']
        self.assertEqual('M55',path[0]['from'])
        self.assertEqual(target,path[-1]['to'])
        self.assertIn('175328',path[-1]['statement'])
        self.assertTrue(all(x['to']==y['from'] for x,y in zip(path,path[1:])))
        self.assertEqual([],growth.explore(self.db,'M55',target,len(path)-1)['paths'])
        self.assertEqual([],growth.explore(self.db,target,'M55')['paths'])
        self.assertTrue(all(x['guard'] and x['sources'] and x['locator'] for x in path))

    def test_all_topics_and_export(self):
        rows=growth.explore(self.db,'X24',limit=1000)
        data=prior.export(self.db)
        facts={v['id'] for v in data['facts'] if v['id'].startswith('fact:X24-')}
        self.assertTrue(facts.issubset({p['end'] for p in rows['paths']}))
        self.assertIn(('fact:X24-return.first','grow:break','fact:X24-return.skip'),data['links'])
        self.assertIn('paper:OAI-Jac',{s['seed'] for s in growth.entries(self.db,['paper:OAI-Jac'])})
        self.assertEqual('implied',growth.explore(self.db,'X16','fact:X24-sign.cost')['paths'][0]['steps'][-1]['relation'])

    def test_guards(self):
        valid=dict(kind='test',move='check all',guard='odd N',**{'from':'M55'})
        for steps in [[valid,valid],[dict(valid,guard=' ')],[dict(valid,kind='proves')],
                      [dict(valid,**{'from':'fact:F.x'})],{},[1]]:
            with self.assertRaises(ValueError):
                growth.validate('fact:F.x',steps)
        with self.assertRaises(ValueError):
            growth.explore(self.db,'missing-seed')
        with self.assertRaises(ValueError):
            growth.explore(self.db,goal='M55')

    def test_a_paper_leaves_frontier_when_read(self):
        row=json.loads(atlas.read('x/rev/gen/X24/frontier.json'))['first'][0]
        self.assertEqual(row['key'],'arxiv:2005.03811')
        self.assertIn('paper:HL-EH',prior.catalogue(self.db,row['id'])['cards'])
        self.assertNotIn(row['id'],{item['id'] for item in growth.frontier(self.db)})
        self.assertEqual(growth.topic('experiments/M55/PRIOR.md#L1',''),
                         growth.topic('experiments/M55/RESULTS.md#L12',''))
        self.assertIsNone(growth.topic('notes/log.md#L1',''))

    def test_cycles_and_retired_routes(self):
        db=sqlite3.connect(':memory:')
        self.addCleanup(db.close)
        db.executescript('create table node(id,kind,body);create table edge(a,rel,b);')
        for k,origins in [('a','b'),('b','a'),('c','b')]:
            f=dict(steps=[dict(kind='test',move='hold',guard='condition',**{'from':x})
                          for x in origins],relation='local',statement=k,scope='test',
                   sources=['M55'],locator='test')
            db.execute("insert into node values(?, 'knowledge',?)",(k,json.dumps(f)))
        self.assertEqual(2,growth.explore(db,'a')['reached'])
        db.execute("insert into edge values('c','supersedes','b')")
        self.assertEqual(0,growth.explore(db,'a')['reached'])
        with self.assertRaises(ValueError):
            growth.explore(db,'b')


if __name__=='__main__':
    unittest.main()
