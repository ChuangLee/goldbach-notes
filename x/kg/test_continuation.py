"""Exhaust short words independently, including noncommuting actions."""
import itertools
import json
import unittest
from fractions import Fraction
from pathlib import Path
from random import Random

import blind
import continuation


def rank(A):
    T=[list(map(Fraction,x)) for x in A]
    n=0
    for j in range(0,len(T[0]) if T else 0):
        i=next((i for i in range(n,len(T)) if T[i][j]),None)
        if i is None:
            continue
        T[n],T[i]=T[i],T[n]
        for r in range(n+1,len(T)):
            c=T[r][j]/T[n][j]
            T[r]=[y-c*x for y,x in zip(T[r],T[n])]
        n+=1
    return n


def direct(v,m):
    return [sum(Fraction(y)*Fraction(m.get(str(j),{}).get(str(k),0))
                for j,y in enumerate(v)) for k in range(len(v))]


def inner(v,x):
    return sum(a*Fraction(x.get(str(i),0)) for i,a in enumerate(v))


class TestContinuation(unittest.TestCase):
    def test_words(self):
        rng=Random(2051)
        for _ in range(48):
            n,m=rng.randint(1,4),rng.randint(1,4)
            v=lambda size:{str(i):rng.choice([0,0,1,-1,'1/3']) for i in range(size)}
            common=dict(starts={i:v(n) for i in 'ab'},
                        moves={a:{str(i):v(n) for i in range(n)} for a in 'lr'},
                        outputs={str(i):v(n) for i in range(m)})
            price={str(i):i for i in range(1,m)}
            basic={'x':v(m)} if rng.randrange(2) else {}
            t,u=v(n),v(m)
            a=blind.run(dict(op='continuation',args=[dict(common,mode='worlds',goal=t,cost=price)]))
            b=continuation.solve(dict(common,mode='questions',goal=u,known=basic))
            first=depth=None
            words={}
            table=[]
            target=[]
            questions=[list(q.values()) for q in basic.values()]
            goal=list(u.values())
            if rank(questions)==rank(questions+[goal]):
                depth=-1
            for d in range(n):
                for start,x in common['starts'].items():
                    for seq in itertools.product('lr',repeat=d):
                        z=list(map(Fraction,x.values()))
                        for letter in seq:
                            z=direct(z,common['moves'][letter])
                        words[(start,)+seq]=z
                        table.append([inner(z,col) for col in common['outputs'].values()])
                        target.append(inner(z,t))
                if first is None and rank(table)!=rank([r+[g] for r,g in zip(table,target)]):
                    first=d
                if depth is None and rank(questions+table)==rank(questions+table+[goal]):
                    depth=d
            self.assertEqual(first,a['first_failure'])
            self.assertEqual(depth,b['depth'])
            self.assertEqual(rank(list(words.values())),b['rank'])
            self.assertEqual(a['transitions'],b['transitions'])
            vectors={i:words[tuple(w)] for i,w in a['words'].items()}
            for parent,act,mix in a['transitions']:
                real=words[(act,)] if parent is None else direct(vectors[parent],common['moves'][act])
                self.assertEqual(real,[sum(Fraction(x)*vectors[k][j] for k,x in mix.items())
                                       for j in range(n)])
            possible=[]
            for r in range(len(price)+1):
                for subset in itertools.combinations(price,r):
                    small=[[row[0]]+[row[int(k)] for k in subset] for row in table]
                    if rank(small)==rank([x+[y] for x,y in zip(small,target)]):
                        possible.append((r,sum(price[i] for i in subset)))
            if possible:
                self.assertEqual(min(possible),(len(a['decision']['query']),a['decision']['load']))
                self.assertIsNone(a['first_rivals'])
            else:
                rivals=a['first_rivals']['worlds']
                for w in rivals:
                    self.assertTrue(all(len(a['words'][j])<=first+1 for j in w))
                sums=lambda c:[sum(v*inner(vectors[i],c) for i,v in bag.items()) for bag in rivals]
                self.assertEqual(len(set(sums(t))),2)
                self.assertTrue(all(len(set(sums(c)))==1 for c in common['outputs'].values()))
            self.assertEqual(b['decision']['possible'],depth is not None)
            if depth is None or depth>=0:
                c=b['decision']['cuts'][-1] if depth is None else b['shorter']
                rivals=c['worlds']
                sums=lambda row:[sum(v*Fraction(row[int(i)]) for i,v in bag.items()) for bag in rivals]
                self.assertEqual(len(set(sums(goal))),2)
                self.assertTrue(all(len(set(sums(row)))==1 for row in questions))
                for w,z in words.items():
                    if depth is None or len(w)<=depth:
                        self.assertEqual(len(set(sums([inner(z,col) for col in common['outputs'].values()]))),1)

    def test_examples(self):
        root=Path(__file__).resolve().parents[2]/'experiments/X51'
        load=lambda name:json.loads((root/(name+'.json')).read_bytes())
        old,new,walk=[continuation.solve(load(k)) for k in ('future-input','future-repair','exits')]
        self.assertEqual(old['first_failure'],10)
        self.assertEqual(new['decision']['query'],['tail'])
        self.assertIsNone(walk['depth'])
        self.assertEqual(walk['decision']['cuts'][-1]['scores'],['1','0'])
        d=load('exits')
        for job in (dict(d,goal={}),dict(d,cost={}),dict(d,starts={}),dict(d,mode='bad'),
                    dict(d,known={'w1':{}}),dict(d,moves={'abc':[]}),dict(d,outputs={'x':{'key':0.1}})):
            with self.assertRaises(ValueError):
                continuation.solve(job)


if __name__=='__main__':
    unittest.main()
