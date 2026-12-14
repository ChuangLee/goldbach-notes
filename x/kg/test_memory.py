from copy import deepcopy
import unittest
from unittest.mock import patch

import atlas
import memory
import pulse


class WorkingState(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.db = atlas.connect()

    @classmethod
    def tearDownClass(cls):
        cls.db.close()

    def test_state(self):
        s = memory.state(self.db,'weight-audit')
        pulse.verify(s)
        self.assertEqual([s['cards'][k]['measure']['value'] for k in s['header']['observations']],
                         [30,28,0])
        self.assertEqual(s['cards']['il:d3645d']['op'],'+')
        self.assertTrue(all(v[-1] is None for v in s['header']['compare']))
        self.assertEqual(s,memory.state(self.db,'task:weight-audit'))
        self.assertEqual(pulse.apply(s,pulse.delta(s,s)),s)
        old = deepcopy(s)
        old['cards'].pop('il:d3645d')
        old['id'] = pulse.digest([old['header'],old['cards']])
        self.assertEqual(pulse.apply(old,pulse.delta(old,s)),s)
        with self.assertRaises(ValueError):
            memory.state(self.db,'not-a-task')

    def test_complete_or_explicit_absence(self):
        direct = {'fact:M62-cross.'+s for s in ('nine','rotate','floor')}
        for role in ['lead',*pulse.ROLES]:
            wide = pulse.frame(self.db,'weight-audit',role)
            self.assertTrue(direct<=wide['cards'].keys())
            self.assertIn('il:d3645d',wide['cards'])
            self.assertIn('tool:M62-weigh',wide['cards'])
            self.assertTrue(wide['header']['observations']['complete'])
            self.assertLessEqual(memory.size(wide),4096)
            narrow = pulse.frame(self.db,'weight-audit',role,2070)
            self.assertFalse(direct & narrow['cards'].keys())
            self.assertEqual(direct,set(narrow['header']['observations']['missing']))
            self.assertLessEqual(memory.size(narrow),2070)
            self.assertEqual(pulse.apply(wide,pulse.delta(wide,narrow)),narrow)

    def test_integrity(self):
        with patch.object(memory.measure,'check',side_effect=ValueError('artifact changed')):
            for fn in (memory.state,pulse.frame):
                with self.assertRaisesRegex(ValueError,'artifact changed'):
                    fn(self.db,'weight-audit')

    def test_complete_state_for_fact(self):
        v = memory.state(self.db,'fact:M62-cross.rotate')
        self.assertEqual(v['header']['observations'],['fact:M62-cross.rotate'])
        self.assertTrue(v['header']['moves'])

    def test_concurrent_append(self):
        # An open graph has its own IL and task universe. Simulate a second
        # writer changing the source files after that connection was opened.
        db = self.db
        self.assertEqual(atlas.il_graph(db),atlas.il_graph())
        self.assertEqual(pulse.tasks_at(db),pulse.portfolio())
        before = pulse.frame(db,'sector-shift','forward')
        snapshot = memory.state(db,'sector-shift')
        parser = atlas.il_parser()
        with patch.object(atlas,'il_parser',return_value=parser), \
             patch.object(parser,'lines',side_effect=AssertionError('reopened IL')), \
             patch('research.records',side_effect=AssertionError('reopened tasks')):
            after = pulse.frame(db,'sector-shift','forward')
            self.assertEqual(before['cards'],after['cards'])
            self.assertEqual(snapshot,memory.state(db,'sector-shift'))

    def test_projected_readings(self):
        s = memory.state(self.db,'screen-control')
        keys = s['header']['observations']
        self.assertEqual(len(keys),4)
        self.assertIn('code',s['cards']['proc:X29-real'])
        self.assertTrue(all(x[-1] is None for x in s['header']['compare']))
        # A supplied budget can force the compact projection as the live agenda grows.
        for limit in range(4096,2048,-96):
            v = pulse.frame(self.db,'screen-control','lead',limit)
            if 'measurement_base' in v['header']:
                break
        decoded = memory.readings(v)
        self.assertEqual(set(decoded),set(keys))
        for k,m in decoded.items():
            a = s['cards'][k]
            self.assertEqual(m['scope'],a['guard'])
            for field in ('metric','target','domain','value'):
                self.assertEqual(pulse.encode(m[field]),pulse.encode(a['measure'][field]))
        self.assertIn('tool:X29-run',v['cards'])
        self.assertIn('il:f335c3',v['cards'])
        self.assertLessEqual(memory.size(v),limit)
        full = pulse.frame(self.db,'screen-control','lead',16384)
        self.assertNotIn('measurement_base',full['header'])
        self.assertEqual(pulse.apply(full,pulse.delta(full,v)),v)
        self.assertEqual(pulse.apply(v,pulse.delta(v,full)),full)
        stale = deepcopy(v)
        stale['header']['measurement_base']['target']['h'] += 2
        with self.assertRaises(ValueError):
            memory.readings(stale)

    def test_heterogeneous_measurements(self):
        values={'fact:a':['m',0,{'kind':'a'},{'n':2},'u'],
                'fact:b':['m',4,{'kind':'b'},{'n':3},'v']}
        cards={k:['id','path',v] for k,v in values.items()}
        for shared in ({},{'target':{},'domain':{}}):
            h=dict(measurement_base=shared,observations={'count':2})
            m=memory.readings(memory.envelope(h,cards))
            for k,(metric,value,target,domain,scope) in values.items():
                self.assertEqual(m[k],dict(metric=metric,value=value,target=target,domain=domain,scope=scope))


if __name__=='__main__':
    unittest.main()
