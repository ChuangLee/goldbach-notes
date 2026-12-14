"""Caps on attention are display limits, not limits on mathematical search."""
import itertools
import json
import subprocess
import unittest
from unittest.mock import patch

import atlas
import research
from lens import scan, trials
from logic import Context
from observe import brief, certificates, observe, survey


class Coverage(unittest.TestCase):
    def test_exhaustive_three_atoms(self):
        subsets = [frozenset(s) for n in range(1,4)
                   for s in itertools.combinations('abc',n)]
        for mask in range(128):
            family = [s for i,s in enumerate(subsets) if (1<<i)&mask]
            witness, cut = certificates(family)
            brute = max(n for n in range(len(family)+1)
                        for group in itertools.combinations(family,n)
                        if all(a.isdisjoint(b) for a,b in itertools.combinations(group,2)))
            self.assertEqual(len(witness),brute)
            self.assertTrue(all(set(x).isdisjoint(y)
                                for x,y in itertools.combinations(witness,2)))
            self.assertEqual(len(cut), min(len(c) for c in subsets+[set()]
                                           if all(c&s for s in family)))
            self.assertTrue(all(s.intersection(cut) for s in family))
        self.assertEqual(certificates([frozenset()]),([],None))

    def test_scoped_deletion(self):
        ctx = Context(*atlas.dataset())
        left = survey(ctx,'rev:MK20',limit=1)
        self.assertEqual((8,2,['o:MKcenter',7]),(left['paths'],len(left['packing']),left['top'][0]))
        one = survey(ctx,'rev:MK20',['o:MKcenter'])
        self.assertEqual(one['samples'],[['o:MKan7','o:MKlambda','o:MKmove']])
        self.assertEqual(survey(ctx,'rev:MK20',left['hit'])['paths'],0)
        self.assertEqual(survey(ctx,'rev:EV19',['o:EVcenter'])['paths'],0)
        self.assertEqual(len(ctx.missing('rev:EV19')),4)
        with self.assertRaises(ValueError):
            survey(ctx,'rev:MK20',['o:EVcenter'])
        with self.assertRaises(ValueError):
            research.plan(2,without=['typo'])

    def test_x22_separate_scopes(self):
        ctx = Context(*atlas.dataset())
        target = 'rev:SC22'
        self.assertEqual(survey(ctx,target)['paths'],7)
        self.assertEqual(survey(ctx,target,['o:SCscreen'])['paths'],3)
        self.assertEqual(survey(ctx,target,['o:SCdist'])['paths'],4)
        self.assertEqual(survey(ctx,target,['o:SCbase','o:SCdist'])['paths'],0)
        self.assertEqual(survey(ctx,target,['o:SCflip'])['paths'],6)
        for atom in ('o:RXfreeze','o:RXmc'):
            self.assertEqual(survey(ctx,target,[atom])['paths'],6)
        self.assertIn(frozenset(('o:RXfreeze','o:RXmc','o:SCdist')),ctx.missing('rev:R0'))
        self.assertFalse(any({'o:RXodd','o:RX196','o:RXpsd'} & path
                             for path in ctx.missing('rev:R0')))

    def test_m57_calibration_path(self):
        ctx = Context(*atlas.dataset())
        triple = ['o:MNthree','o:MRrow','o:MRsum']
        self.assertEqual(survey(ctx,'rev:MR57')['samples'],[triple])
        for atom in triple:
            self.assertEqual(survey(ctx,'rev:MR57',[atom])['paths'],0)
        self.assertIn(frozenset(triple),ctx.missing('rev:R0'))
        self.assertFalse(any({'o:MRbit','o:MRinfo','o:MRdual'} & path
                             for path in ctx.missing('rev:R0')))

    def test_active_goal_and_conflicts(self):
        report = observe('rev:MK20',assume=['o:MKan7','o:MKlambda','o:MKmove'])
        self.assertTrue(report['routes']['active'])
        self.assertIsNone(report['routes']['hit'])
        with self.assertRaises(ValueError):
            observe(seed='no-such-IL-file')

    def test_stable_priorities(self):
        tasks = research.portfolio()
        def ids():
            return [x['id'] for x in research.plan(6)['next']]
        old = ids()
        with patch('research.portfolio',return_value=dict(reversed(list(tasks.items())))):
            self.assertEqual(ids(),old)
        self.assertEqual(research.plan(40,without=['o:MKcenter'])['shared']['mark'][1],1)
        self.assertNotIn('walk',old)

    def test_replay(self):
        if subprocess.run(['git','cat-file','-e','53b593f^{commit}'],cwd=atlas.ROOT,
                          stderr=subprocess.DEVNULL).returncode:
            self.skipTest('archive or shallow clone without pre-X20 history')
        report = observe('rev:EV19',at='53b593f',seed='R19')
        self.assertEqual(report['tree_round'],17)
        self.assertEqual(report['routes']['top'][0],['o:EVcenter',4])
        self.assertNotIn('X20', json.dumps(report))
        self.assertEqual(report['hypotheses']['actions']['mark'][0],'X16')
        self.assertEqual(report['hypotheses']['actions']['sf'][0],'R19')
        contact = next(x for x in report['finite']['cross'] if x['order'] == ['mark','sf'])
        self.assertEqual([s[0] for s in contact['anchors']],['X16','R19'])
        with self.assertRaises(ValueError):
            observe('rev:MK20',at='53b593f')
        with self.assertRaises(ValueError):
            observe(at='--help')

    def test_connections_are_hypotheses(self):
        files = {'A.il':'> mark factor : joint | via:abcd12',
                 'B.il':'> joint factor : rare | why:mark',
                 'C.il':'> upper : plain | why:mark factor joint'}
        hits = scan(files,[],[])['contacts']
        self.assertEqual(len(hits),1)
        self.assertEqual(hits[0]['shared'],['factor','joint'])
        files['B.il'] += ' | re:' + hits[0]['claims'][0][3:]
        self.assertEqual(scan(files,[],[])['contacts'],[])

    def test_revisit_needs_new_observation(self):
        task = dict(id='old',state='parked',history=[dict(evidence='bus:15')],reopen='joint')
        files = {'R.il':'> joint : fact','X.il':'+9 joint question'}
        bus = [[14,'B','res','R',{}],[16,'A','res','X',{}]]
        self.assertFalse(scan(files,[task],bus)['revisit'])
        files['X.il'] = '> joint : fact2'
        self.assertEqual(scan(files,[task],bus)['revisit'][0]['bus'],16)
        self.assertEqual(task['state'],'parked')

    def test_projections(self):
        report = trials({'mark','degree','sf'})
        self.assertEqual(report['orders'][0]['row'],(2,0,0))
        self.assertEqual(report['pooled_collision']['outputs'],[None,2])
        self.assertIn(['q>=2'],report['minimal_extensions'])
        self.assertFalse(trials({'mark','degree'})['orders'])

    def test_startup_and_new_branch(self):
        db = atlas.connect()
        try:
            view = brief(db,research.portfolio()['rows'],1)
            self.assertEqual((view['goal'],view['paths'],view['disjoint']),('rev:RF21',5,1))
            self.assertEqual(view['watch'][0],['o:RFbase',5])
            src = atlas.source_map(db,'rev:RF21')
            self.assertIn('paper:Fan-rough',src['papers'])
            self.assertEqual(len(src['missing_routes']),5)
            ctx = Context(*atlas.dataset())
            self.assertEqual(len(survey(ctx,'rev:RF21',['o:RFmix'])['samples']),3)
            self.assertEqual(len(ctx.missing('rev:RFproject')),3)
            self.assertEqual(len(ctx.missing('rev:RFenergy')),4)
            self.assertFalse(any('rev:LDpp' in r for r in src['missing_routes']))
            self.assertEqual(brief(db,research.portfolio()['minimum'],1)['goal'],'rev:MN50')
            dual = brief(db,research.portfolio()['residual'],2)
            self.assertEqual(dual['goal'],'rev:RF21')
            self.assertIn('rev:RFdual',dual['diagnostics'])
        finally:
            db.close()


if __name__=='__main__':
    unittest.main()
