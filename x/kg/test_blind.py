"""Recombination with independent labels. Exact moment certificates."""
from copy import deepcopy
from fractions import Fraction
from math import prod, factorial
from random import Random
from itertools import combinations
from pathlib import Path
import unittest
import json

import blind
import resolution
import recombine


class Completion(unittest.TestCase):
    def test_address(self):
        path=Path(__file__).resolve().parents[2]/'experiments/X51/recombination-input.json'
        sample=json.loads(path.read_text())
        data=sample['data']
        job=dict(op='closure',args=[data])
        menu=blind.run(job)
        result=blind.run(dict(op='retest',args=[menu,sample['target']]))
        self.assertEqual(menu['tried'],252)
        self.assertEqual(len(menu['worlds']),4)
        self.assertEqual(result['seed']['query'],['[[0,1],[0,2],[1,2]]'])
        self.assertTrue(result['alone']['possible'])
        self.assertFalse(result['full_graph']['possible'])
        self.assertEqual(result['alone']['query'],['["778829",2]'])
        a,b=result['same_graph']
        f=menu['graphs'][b][1]
        self.assertEqual(menu['graphs'][b][0],a)
        self.assertNotEqual(result['task'][a],result['task'][b])
        self.assertEqual(sorted(f),menu['worlds'][a])
        self.assertEqual(sorted(f.values()),menu['worlds'][b])
        from math import gcd
        for x,y in combinations(f,2):
            self.assertEqual(gcd(int(x),int(y)),gcd(int(f[x]),int(f[y])))
        # Equal supervised targets cannot change generated questions.
        zero={x:0 for x in sample['target']}
        self.assertEqual(0,recombine.evaluate(menu,zero)['alone']['calls'])
        self.assertEqual(menu,blind.run(job))
        self.assertFalse(recombine.evaluate(recombine.generate(dict(data,anchors={})),
                                           sample['target'])['alone']['possible'])
        for bad in (dict(data,seeds=[[],[]]),dict(data,edges=data['edges']*2),
                    dict(data,depth=6),dict(data,anchors={next(iter(data['tags'])):[]})):
            with self.assertRaises(ValueError):
                recombine.generate(bad)

    def test_shapes(self):
        pats=recombine.patterns(5)
        self.assertEqual([sum(len(E)==e for E,n in pats) for e in range(1,6)],
                         [1,1,3,5,12])
        for E,n in pats:
            V={a for e in E for a in e}
            graph={a:{b for b in V if tuple(sorted((a,b))) in E} for a in V}
            self.assertEqual(recombine.count(E,n,V,graph),1)
        # Two readings are identical individually, differing jointly.
        table=dict(tags={'u':['x'],'v':['y'],'w':['x','y'],'z':[]},
                   edges=[],seeds=[['u','v'],['w','z']],anchors={'a':['x','y']})
        menu=recombine.generate(table)
        self.assertEqual(menu['first'],[['a',2]])
        self.assertEqual(menu['external'],[['["a",2]',[0,1],2]])


class Moments(unittest.TestCase):
    def test_fractional(self):
        r=Random(8151)
        for _ in range(160):
            x=[0]+sorted(r.sample(range(1,45),r.randint(0,8)))
            h=[Fraction(r.randrange(9),r.randrange(1,12)) for _ in x]
            order=r.randrange(len(x)+3)
            data=dict(order=order,sites=x,caps=list(map(str,h)))
            answer=blind.run(dict(op='resolution',args=[data]))
            self.assertTrue(resolution.check(data,answer))
            # Exhaust every interpolation basis, including when caps vanish.
            loss=min(sum((w*abs(prod(Fraction(t-j,t) for t in roots))
                          for j,w in zip(x[1:],h[1:])),Fraction())
                     for roots in combinations(x[1:],min(order,len(x)-1)))
            self.assertEqual(loss,Fraction(answer['normalized_tail']))
            self.assertEqual(min(h[0],loss),Fraction(answer['diameter']))
            for row in answer['rivals']:
                b=list(map(Fraction,row))
                q=list(map(Fraction,answer['polynomial']))
                est=Fraction(answer['constant'])+sum(v*sum(c*t**j for j,c in enumerate(q))
                                                     for t,v in zip(x,b))
                self.assertEqual(abs(b[0]-est),Fraction(answer['radius']))

    def test_certificate(self):
        data=dict(order=16,caps=[str(Fraction(8**j,factorial(j))) for j in range(65)])
        certificate=resolution.solve(data)
        self.assertTrue(0<Fraction(certificate['diameter'])<1)
        for field in ('diameter','constant','radius','rivals','polynomial'):
            c=deepcopy(certificate)
            if field=='rivals':
                c[field][0][1]='2'
            elif field=='polynomial':
                c[field][0]='-1'
            else:
                c[field]='123'
            with self.assertRaises(ValueError):
                resolution.check(data,c)
        for bad in (dict(caps=[1,-1]),dict(caps=[0.5]),dict(sites=[1,2]),
                    dict(order=-1),dict(caps=[1,2],sites=[0,0])):
            with self.assertRaises(ValueError):
                resolution.solve({**data,**bad})


if __name__=='__main__':
    unittest.main()
