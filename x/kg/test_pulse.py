"""Replay both warm state and conflict paths; no external service."""
from copy import deepcopy
import json
import unittest
from unittest.mock import patch

import atlas
import pulse
import relay
from logic import Context


class Pulse(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.db = atlas.connect()
        cls.views = {r:pulse.frame(cls.db,'cofactor-cut',r) for r in pulse.ROLES}

    @classmethod
    def tearDownClass(cls):
        cls.db.close()

    def test_forward_can_recover_secondary_procedures(self):
        _,order,direct = pulse.layout(self.db,'hit-product','forward')
        names = [k for k in direct if k.startswith('proc:')]
        self.assertGreater(len(names),1)
        self.assertTrue(set(names)<=set(order))
        view = pulse.frame_for_reads(self.db,'hit-product','forward',names)
        pulse.verify(view)
        self.assertTrue(view['header']['observations']['complete'])
        self.assertTrue(set(names)<=view['cards'].keys())

    def test_rewrite(self):
        status = relay.status(self.db)
        self.assertEqual(status['adv:R19:RAT'],['rev:RAT19','blind','rewritten'])
        self.assertEqual(status['adv:X25:RXmc'],['rev:RXmc','blind','imported'])
        # Match current admission state, also after a future manual import.
        ctx = Context(*atlas.dataset())
        for key in ('MKzero','MKcarry'):
            if status['adv:R19:'+key][2]=='proposed':
                self.assertEqual(ctx.missing('rev:'+key),[])
        for key,d in status.items():
            if d[2]=='rewritten':
                self.assertFalse(self.db.execute(
                    "select 1 from edge where a=? and rel='reads'",(key,)).fetchone())

    def test_view(self):
        views = self.views
        self.assertEqual(len({v['id'] for v in views.values()}),3)
        for r,v in views.items():
            pulse.verify(v)
            self.assertLessEqual(len(pulse.encode(v).encode())+1,4096)
            self.assertIn('rev:RXcut',v['cards'])
            self.assertEqual(v['header']['role'],r)
        self.assertIn('world:MF',views['opponent']['cards'])
        self.assertIn('o:RXmc',views['reverse']['header']['need']['first'])
        self.assertTrue(any(k.startswith('tool:') for k in views['forward']['cards']))
        with self.assertRaises(ValueError):
            pulse.frame(self.db,'rev:R0','lead',97)
        with self.assertRaises(ValueError):
            pulse.frame(self.db,'wrong-task')

    def test_ledger(self):
        self.assertEqual(pulse.active([[9,'B','claim','r',[]],[10,'A','claim','r',[]],
                                       [8,'B','res','r',[]]]),[['A','r',10]])
        self.assertEqual(pulse.agenda()['live'][0],max(k[0] for k in atlas.records('x/rev/cuts.jsonl')))

    def test_patch(self):
        x = self.views['forward']
        y = pulse.frame(self.db,'cofactor-cut','forward',2100)
        self.assertEqual(pulse.apply(x,pulse.delta(x,y)),y)
        self.assertEqual(pulse.apply(y,pulse.delta(y,x)),x)
        self.assertEqual(set(pulse.delta(x,x)),{'id','base'})
        with self.assertRaises(ValueError):
            pulse.apply(y,pulse.delta(x,y))
        with self.assertRaises(ValueError):
            pulse.delta(x,self.views['reverse'])
        damaged = deepcopy(x)
        damaged['cards'].popitem()
        with self.assertRaises(ValueError):
            pulse.delta(x,damaged)

    def test_gather(self):
        replies = [dict(role=r,focus='task:cofactor-cut',limit=4096,base=v['id'],
                        reads=[next(iter(v['cards']))],grade='灵感',say='run',next='delete')
                   for r,v in self.views.items()]
        a = pulse.fuse(self.db,replies)
        b = pulse.fuse(self.db,replies[::-1])
        self.assertEqual(pulse.encode(a),pulse.encode(b))
        for mutation in (dict(base='stale'),dict(reads=['il:unknown']),dict(next=''),
                         dict(role='reverse'),dict(focus='other')):
            with self.assertRaises(ValueError):
                pulse.fuse(self.db,[dict(replies[0],**mutation),*replies[1:]])
        with self.assertRaises(ValueError):
            pulse.fuse(self.db,replies[:2])
        with patch.object(pulse,'agenda',return_value=dict(pulse.agenda(),active=[],
                                                             carried=[-1])):
            with self.assertRaisesRegex(ValueError,'stale'):
                pulse.fuse(self.db,replies)
            saved = [dict(a,view=self.views[a['role']]) for a in replies]
            self.assertEqual(pulse.fuse(self.db,saved),a)
        # Change only a source field, leaving the packet's short title fixed.
        node = pulse._node
        def corrected(db,k):
            kind,title,body,path = node(db,k)
            if k=='rev:RXcut':
                body = json.dumps(dict(json.loads(body),src='changed'))
            return kind,title,body,path
        with patch.object(pulse,'_node',corrected):
            with self.assertRaisesRegex(ValueError,'stale'):
                pulse.fuse(self.db,replies)
            with self.assertRaisesRegex(ValueError,'stale'):
                pulse.fuse(self.db,saved)

    def test_no_projected_proof(self):
        before = Context(*atlas.dataset()).missing('rev:R0')
        pulse.frame(self.db,'rev:MKcarry')
        self.assertEqual(before, Context(*atlas.dataset()).missing('rev:R0'))


if __name__=='__main__':
    unittest.main()
