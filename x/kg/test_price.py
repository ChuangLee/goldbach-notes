from contextlib import closing
from copy import deepcopy
from fractions import Fraction as Q
import itertools
import json
from pathlib import Path
import random
import tempfile
import unittest
from unittest.mock import patch

import atlas
import price
import pulse
import weigh


class Price(unittest.TestCase):
    def checked(self,p):
        answer=price.solve(p)
        with patch.object(price,'simplex',side_effect=AssertionError), \
             patch.object(price,'shortcut',side_effect=AssertionError):
            return price.verify(p,answer)

    def test_signed_rational_and_degeneracy(self):
        p=dict(target=[1,-1],bounds=[dict(id='total',row=[1,1],lo='3/2',hi='3/2'),
                                     dict(id='floor',row=[1,0],lo='1/7')])
        self.assertEqual(self.checked(p)['value'],'-17/14')
        self.assertEqual(self.checked(dict(p,sense='max'))['value'],'3/2')
        # A classical cycling tableau, with exact half-integer entries.
        v=[[1,-11,-5,18],[1,-3,-1,2],[1,0,0,0]]
        p=dict(target=[10,-57,-9,-24],sense='max',
               bounds=[dict(id=str(j),row=r,hi=int(j==2)) for j,r in enumerate(v)])
        self.assertEqual(self.checked(p)['value'],'1')

    def test_separation_and_rays(self):
        p=dict(target=[1,2],bounds=[dict(id='x',row=[1,0],lo=2,hi=1)])
        self.assertEqual(self.checked(p)['status'],'infeasible')
        bad=price.solve(p)
        bad['certificate']['uses']={}
        with self.assertRaises(ValueError):
            price.verify(p,bad)
        p['bounds'][0]['hi']=4
        p['sense']='max'
        self.assertEqual(self.checked(p)['status'],'unbounded')
        bad=price.solve(p)
        bad['certificate']['ray']=[1,0]
        with self.assertRaises(ValueError):
            price.verify(p,bad)
        self.assertEqual(self.checked(dict(mode='minorant',target=[-1],cells=[]))['status'],
                         'unbounded')

    def test_bad_inputs(self):
        for p in (dict(target=[],bounds=[]),dict(target=[True],bounds=[]),
                  dict(target=[0.1],bounds=[]),dict(target=[1],bounds=[],labels=[{}]),
                  dict(target=['1/0'],bounds=[]),dict(target=[1],bounds=[],ub=5),
                  dict(target=[1],bounds=[dict(id='x',row=[1],lo=0)]*2),
                  dict(target=[1],bounds=[dict(id='x',hi=1)]),
                  dict(mode='uniform',target=[1],cells=[[1]],cost=[-1]),
                  dict(mode='margins',row=[1],col=[0],m=[[1]]),
                  dict(mode='margins',row=[0],col=[0],m=[[-1]]),
                  dict(mode='margins',row=[0],col=[0],m=[[1,2]])):
            with self.subTest(p=p), self.assertRaises(ValueError):
                price.solve(p)

    def test_fraction(self):
        p=dict(target=[1,0],labels=['a','b'],bounds=[
            dict(id='a',row=[1,0],lo=1,hi=2),dict(id='b',row=[0,1],lo=1,hi=4)])
        self.assertEqual(self.checked(price.normalize(p,[1,1],2,6))['value'],'1/5')
        p['sense']='max'
        self.assertEqual(self.checked(price.normalize(p,[1,1],2,6))['value'],'2/3')
        for s in [(0,2),(-2,-1),(3,2)]:
            with self.assertRaises(ValueError):
                price.normalize(p,[1,1],*s)

    def test_tampering(self):
        p=dict(target=[1],bounds=[dict(id='p',row=[1],lo=3)])
        out=price.solve(p)
        for k,v in [('point',[2]),('point',[4]),('uses',{'q.lo':1}),
                    ('uses',{'p.lo':-1}),('uses',{}),('ray',[1]),('status','fake')]:
            bad=deepcopy(out)
            bad['certificate'][k]=v
            with self.assertRaises(ValueError):
                price.verify(p,bad)
        with self.assertRaises(ValueError):
            price.verify(dict(p,labels=['same optimum, different input']),out)
        with self.assertRaises(ValueError):
            price.verify(p,{'certificate':{}})

    def test_reconstruct_readings(self):
        p=dict(mode='uniform',target=[-1,2,4,0],cells=[[0,1,1,0],[1,0,0,0]],
               cost=['1/3',0])
        for mode in ('uniform','minorant'):
            q=self.checked(dict(p,mode=mode))
            w,z=map(lambda arr:list(map(Q,arr)),(q['weights'],q['motion']))
            e=Q(q['error'])
            err=[a-price.dot(w,b) for a,b in zip(p['target'],zip(*p['cells']))]
            self.assertTrue(all((-e if mode=='uniform' else 0)<=x<=e for x in err))
            self.assertEqual(Q(q['value']),e+abs(w[0])/3)
            self.assertEqual(Q(q['value']),price.dot(p['target'],z))

    def test_cut_boundary(self):
        with patch.object(price,'simplex',side_effect=AssertionError):
            self.assertEqual(price.command('@X28-edge')['result']['value'],'8')
        for name,v in [('m62',2),('next',10),('chain',40),('dense',40)]:
            a=price.command('@X28-'+name)['result']
            self.assertEqual(int(a['value']),v)
            self.assertEqual(sum(max(0,-x) for row in a['table'] for x in row),v)
        p=dict(mode='margins',m=[[1]],row=[2],col=[2])
        self.assertEqual(self.checked(p)['status'],'infeasible')

    def test_m62_census(self):
        examples=atlas.obj('experiments/M62/cross.json')
        panels=[r for n in examples for r in n['witnesses9']]
        shortcut=total=0
        for s in panels:
            p=dict(mode='margins',m=s['m'],row=s['row'],col=s['col'])
            cost=int(self.checked(p)['value'])
            self.assertEqual(cost,weigh.margins(p)['pairs'])
            self.assertEqual(cost,s['need'])
            total+=cost
            shortcut+=int(price.shortcut(p) is not None)
        self.assertEqual((len(panels),total,shortcut),(68,73,44))

    def test_small_joint_reports(self):
        rng=random.Random(2865)
        for a,b in [(2,2),(2,3),(3,3),(4,2)]:
            for _ in range(10):
                m=[[rng.randint(0,7) for _ in range(b)] for _ in range(a)]
                v=[[rng.randint(-x,x) for x in row] for row in m]
                p=dict(mode='margins',m=m,row=list(map(sum,v)),col=list(map(sum,zip(*v))))
                actual=int(self.checked(p)['value'])
                if a==b==2:
                    self.assertEqual(weigh.margins(p)['pairs'],actual)
                c,r,_=price.program(p)
                self.assertEqual(actual,int(price.inspect(p,price.simplex(c,r))['value']))
                if min(p['row']+p['col'])>=0:
                    q=max(sum(x*y for x,y in zip(p['row'],s))-
                          sum(x*y for x,y in zip(p['col'],t))-
                          sum(x*y*(1-z) for y,row in zip(s,m) for x,z in zip(row,t))
                          for s in itertools.product((0,1),repeat=a)
                          for t in itertools.product((0,1),repeat=b))
                    self.assertLessEqual(q,actual)
                    self.assertLessEqual(actual,q+(min(a,b)-2)*max(0,q-min(map(min,m))))

    def test_graph_and_counterfactual(self):
        key='@X28-cover-bound'
        out=price.command(key,'')
        self.assertTrue(out['verified'])
        self.assertGreater(Q(out['result']['value']),Q('0.0222'))
        self.assertEqual(price.command(key,drop=['coverage'])['result']['value'],'0')
        with self.assertRaises(ValueError):
            price.command(key,drop=['missing'])
        with self.assertRaises(ValueError):
            price.command(key,'',drop=['coverage'])
        with closing(atlas.connect()) as db:
            n,=db.execute("select count(*) from node where kind='certificate' and id like 'case:X28-%'").fetchone()
            self.assertGreaterEqual(n,18)
            for role in pulse.ROLES:
                v=pulse.frame(db,'rough-cover',role)
                self.assertIn('case:X28-cover-bound',v['cards'])
                self.assertIn(out['result']['value'],pulse.encode(v))
            self.assertEqual(db.execute("select count(*) from edge where a='rev:XC65' and rel='checks' and b='case:X28-cover-bound'").fetchone()[0],1)

    def test_displaced_readings(self):
        def view(db,focus,role,limit):
            return dict(cards={'known':1} if limit>=6000 else {},limit=limit)
        with patch.object(pulse,'frame',side_effect=view):
            self.assertEqual(pulse.frame_for_reads(None,'t','opponent',['known'])['limit'],8192)
            self.assertEqual(pulse.frame_for_reads(None,'t','opponent',['known'],ceiling=6500)['limit'],6500)
            with self.assertRaisesRegex(ValueError,'missing'):
                pulse.frame_for_reads(None,'t','opponent',['missing'],ceiling=7000)
            with self.assertRaises(ValueError):
                pulse.frame_for_reads(None,'t','opponent',[],ceiling=7000)

    def test_file_round_trip(self):
        with tempfile.TemporaryDirectory() as path:
            p=Path(path)/'input.json'
            out=Path(path)/'cert.json'
            p.write_text(json.dumps(dict(target=[1],bounds=[])))
            out.write_text(json.dumps(price.command(str(p))))
            self.assertTrue(price.command(str(p),str(out))['verified'])
            with self.assertRaises(ValueError):
                price.read_case({'src':'../escape.json'})


if __name__=='__main__':
    unittest.main()
