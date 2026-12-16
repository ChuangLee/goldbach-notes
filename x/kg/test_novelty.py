"""A ledger can reconcile perfectly and still miss a stronger theorem."""
import tempfile
import unittest

import atlas
import conclusion
import novelty
import reuse
import review


class Novelty(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.db = atlas.connect(cache=cls.tmp.name)

    @classmethod
    def tearDownClass(cls):
        cls.db.close()
        cls.tmp.cleanup()

    def test_old_claim_and_later_comparison(self):
        s = novelty.reports(self.db, 'X97')['sheets']
        old = next(row for row in s if row['survey'] == 'survey:X97-tools')
        claim = 'fact:X97-tools.first'
        self.assertTrue(old['ledger_ok'])
        self.assertIn(claim, old['gaps'])
        self.assertIn('fact:X101-prior.binary', old['follow'][claim])
        self.assertEqual(old, reuse.audit(self.db,'X97-tools')['comparison'])
        updated = novelty.reports(self.db, 'survey:X101-prior')['sheets'][0]
        self.assertIn('fact:X101-prior.binary', updated['mapped'])
        self.assertTrue(novelty.reports(self.db, 'X99999')['missing'])
        plan = novelty.prompt(self.db, 'X99999', [claim])
        self.assertEqual(plan['check'], 'think novelty X99999')
        self.assertTrue(plan['see'])
        for role in review.ROLES:
            self.assertNotIn('novelty', review.main(['X97-tools',role]))

    def test_claim_source_and_access(self):
        doc = dict(id='tmp',date='2026-12-16',targets=['X97'],scope='t')
        p = 'paper:X101-bai'
        cross = {'from':[p], 'via':'map', 'delta':'extra result', 'test':'critical case'}
        def row(**changes):
            return conclusion.normalize(doc,dict(id='ex',relation='local',statement='s',
                                                 locator='1',contrast={**cross,**changes}))
        fid, f = row()
        self.assertEqual(f['sources'],[p])
        self.assertEqual(conclusion.view(f)['contrast'],cross)
        self.assertFalse(f['basis'])
        for d in ({'from':[]},{'from':['fact:tmp.other']},{'delta':''},{'test':' '}):
            with self.assertRaises(ValueError):
                row(**d)
        for stage,access in [('read','secondary'),('read','abstract'),('pending','text'),
                             ('read','preprint'),('reused','text')]:
            card = dict(id=p, stage=stage,access=access,locator='Theorem')
            ledger = dict(survey='survey:tmp',ok=True,cards=[card],next='next')
            out = novelty.compare(self.db, ledger, [(fid,f)])
            self.assertEqual(out['residual'],[fid])
            self.assertEqual(out['indirect'], [fid] if access in ('secondary','abstract')
                             or stage=='pending' else [])
            self.assertEqual(out['pending'],[p] if stage=='pending' else [])

    def test_missing_one_source(self):
        link = 'paper:X101-bai'
        record = dict(relation='implied', basis=[link,'paper:other'], map='m', statement='s')
        card = dict(id=link, stage='read', access='text', locator='Theorem')
        ledger = dict(survey='survey:tmp', ok=False, cards=[card], next='next')
        out = novelty.compare(self.db, ledger, [('fact:tmp.example', record)])
        self.assertEqual(out['indirect'], ['fact:tmp.example'])
