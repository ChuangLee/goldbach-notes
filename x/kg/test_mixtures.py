from fractions import Fraction
from itertools import combinations
from pathlib import Path
from random import Random
import json
import unittest

import blind
import mixtures


def rank(M):
    if not M:
        return 0
    n=0
    for j in range(len(M[0])):
        for i in range(n,len(M)):
            if M[i][j]:
                M[n],M[i]=M[i],M[n]
                for u in range(n+1,len(M)):
                    a=Fraction(M[u][j],M[n][j])
                    M[u]=[b-a*d for b,d in zip(M[u],M[n])]
                n+=1
                break
    return n


class Linear(unittest.TestCase):
    def test_all_plans(self):
        r=Random(4851)
        for k in range(65):
            n=r.randint(1,7)
            cols=list('abcd')
            x={str(i):{c:r.randint(-2,2) for c in cols+['free']} for i in range(n)}
            t={i:r.randint(-2,2) for i in x}
            cost={j:r.randint(0,8) for j in cols}
            data=dict(rows=x,cost=cost,known=['free'])
            out=mixtures.solve(data,t)
            for c in out['cuts']:
                a,b=c['worlds']
                def read(key,s):
                    return sum(x[i][key]*m for i,m in s.items())
                self.assertEqual(read('free',a),read('free',b))
                self.assertEqual([j for j in cols if read(j,a)!=read(j,b)],c['separates'])
                self.assertNotEqual(*c['scores'])
            options=[]
            for m in range(5):
                for subset in combinations(cols,m):
                    def vectors():
                        return [[x[i][j] for i in x] for j in subset+('free',)]
                    if rank(vectors())==rank(vectors()+[list(t.values())]):
                        options.append((m,sum(cost[j] for j in subset)))
            self.assertEqual(bool(options),out['possible'])
            if options:
                self.assertEqual(min(options),(len(out['query']),out['load']))
            else:
                self.assertFalse(out['cuts'][-1]['separates'])

    def test_product(self):
        D=Path(__file__).resolve().parents[2]/'experiments/X51'
        v=json.loads((D/'joint-address.json').read_text())
        plan=blind.run(dict(op='mixtures',args=[v['input'],v['target']]))
        self.assertEqual(plan,json.loads((D/'synthesis.json').read_text())['plan'])
        self.assertEqual(plan['query'],['["w","313"]'])
        for row,g in v['target'].items():
            x=v['input']['rows'][row]
            y=sum(Fraction(z)*x.get(j,0) for j,z in plan['formula'].items())
            y+=Fraction(plan['formula'][plan['query'][0]])*x.get('w',0)*x.get('313',0)
            self.assertEqual(g,y)
        for bad in (dict(cost={'w':1}),dict(cross=[['x',{'w':3}]]),dict(known=[])):
            with self.assertRaises(ValueError):
                mixtures.solve({**v['input'],**bad},v['target'])


if __name__=='__main__':
    unittest.main()
