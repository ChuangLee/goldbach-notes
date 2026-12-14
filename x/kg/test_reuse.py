"""Verify the second name of an exact node and explicit reading coverage."""
import json
import tempfile
import unittest

import atlas
import reuse


class Reuse(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp=tempfile.TemporaryDirectory()
        cls.db=atlas.connect(cache=cls.tmp.name)

    @classmethod
    def tearDownClass(cls):
        cls.db.close()
        cls.tmp.cleanup()

    def test_exact_name_collision(self):
        r=reuse.batch(self.db,['C4','Ｃ４','rev:SCrect','C4'],limit=1)
        self.assertEqual(len(r['queries']),3)
        exact,wide,rect=r['queries']
        self.assertEqual(exact['exact'],'C4')
        for q in (exact,wide):
            self.assertIn('survey:X25-rectangle',q['aliases'])
            self.assertNotIn('fact:X25-rectangle.overlap',q['direct'])
        self.assertIn('fact:X25-rectangle.overlap',rect['direct'])
        self.assertIn('fact:X22-mirror.sidon',rect['direct'])
        self.assertIn('map',r['facts']['fact:X25-rectangle.cycle'])

    def test_aliases_do_not_promote_analogies(self):
        r=reuse.batch(self.db,['gain graph','unseen7777777 sifting limit'])
        self.assertIn('survey:X25-rectangle',r['queries'][0]['aliases'])
        self.assertEqual(r['queries'][1]['mode'],'some-terms')
        self.assertEqual(r['queries'][1]['direct'],[])

    def test_paper_versions_and_access(self):
        r=reuse.batch(self.db,['1103.2879','arXiv:1103.2879v1','2612.15815'])
        x,y,z=r['queries']
        self.assertEqual(x['direct'],y['direct'])
        self.assertIn('fact:X25-rectangle.box',x['direct'])
        self.assertEqual(r['readings']['paper:IS-inverse']['access'],'abstract')
        self.assertEqual(r['readings']['paper:IS-box13']['access'],'text')
        self.assertIn('fact:X25-rectangle.shift',z['direct'])
        self.assertEqual(r['facts']['fact:X25-rectangle.shift']['relation'],'boundary')

    def test_ledger_coverage(self):
        full=reuse.audit_all(self.db)
        self.assertEqual(full['library'],full['distinct_cards']+len(full['outside_surveys']))
        for paper,links in full['outside_surveys'].items():
            self.assertTrue(links)
            for key,rel in links:
                self.assertIn(paper,reuse.linked(self.db,key,'source:'+rel))
        self.assertTrue(full['ok'],full['errors'])
        self.assertIn('survey:X22-mirror',full['without_ledger'])
        x=reuse.audit_all(self.db,'X25-')
        self.assertNotIn('outside_surveys',x)
        self.assertEqual(x['without_ledger'],[])
        self.assertEqual(x['distinct_cards'],sum(x['by_stage'].values()))
        self.assertGreaterEqual(x['knowledge'],32)
        self.assertEqual(x['by_stage']['inferred'],0)
        with self.assertRaises(ValueError):
            reuse.audit_all(self.db,'no-matching-survey-')

    def test_audit_and_unlinked_card(self):
        doc=reuse.audit(self.db,'X25-rectangle')
        self.assertTrue(doc['explicit'] and doc['ok'])
        self.assertTrue(any(r['stage']=='pending' for r in doc['cards']))
        self.assertFalse(reuse.audit(self.db,'X22-mirror')['explicit'])
        with self.assertRaises(ValueError):
            reuse.audit(self.db,'unknown-overlay')
        # Mutate only this private temporary database and always roll back.
        key='survey:X25-rectangle'
        _,payload=reuse.content(self.db,key)
        log=payload['reading_log']
        log['read'].remove('paper:IS-box13')
        log['read']+=['paper:KLP-uniform','paper:no-such-reading']
        self.db.execute('savepoint test_log')
        try:
            self.db.execute('update node set body=? where id=?',(json.dumps(payload),key))
            out=reuse.audit(self.db,key)
            self.assertFalse(out['ok'])
            self.assertIn(key,reuse.audit_all(self.db)['errors'])
            self.assertEqual(out['unlogged'],['paper:IS-box13'])
            self.assertIn('paper:KLP-uniform',out['uncited'])
            self.assertEqual(out['missing'],['paper:no-such-reading'])
        finally:
            self.db.execute('rollback to test_log')
            self.db.execute('release test_log')
