"""Compare tail classifications with fresh blocks and eliminate all rational rows."""
from fractions import Fraction
from math import gcd,prod
from random import Random
import unittest

import blind
import tailspace


def advance(x,m):
    return {k:sum(x[j]*m[j].get(k,0) for j in m) for k in m}


def reconstruct(M,v):
    # Gauss elimination, using a row as pivot then removing that row.
    rows=[[*map(Fraction,a),Fraction(b)] for a,b in zip(M,v)]
    while rows and len(rows[0])>1:
        r=next((k for k,t in enumerate(rows) if t[0]),None)
        if r is not None:
            p=rows.pop(r)
            rows=[[a-b*(t[0]/p[0]) for a,b in zip(t,p)] for t in rows]
        rows=[t[1:] for t in rows]
    return not any(t[-1] for t in rows)


class TestTailspace(unittest.TestCase):
    def test_shifted(self):
        rng=Random(5116)
        for _ in range(64):
            n=rng.randint(1,5)
            keys=list('abcde')[:n]
            vector=lambda:{i:rng.choice([0,0,-1,1,2]) for i in keys}
            move={k:vector() for k in keys}
            if rng.randrange(2):
                move={k:{j:v for j,v in a.items() if j>=k} for k,a in move.items()}
            obs={k:vector() for k in 'ABCD'}
            start=vector()
            job=dict(start=start,move=move,outputs=obs,left=['A','B'],right=['C','D'])
            result=blind.run(dict(op='tailspace',args=[job]))
            self.assertEqual(sum(Fraction(v) for v in result['density'].values()),1)
            ans=[]
            x=start
            for j in range(46):
                ans.append({k:sum(x[i]*v[i] for i in keys) for k,v in obs.items()})
                x=advance(x,move)
            for cell in result['cells']:
                for ps in cell['divides']:
                    D=prod(ps)
                    early=[j for j in range(result['transient']) if any(gcd(s,D)==1
                          and 2*j+1<2*s and 3*s<4*j+6 for s in range(1,20,2))]
                    self.assertEqual(cell['early'],early)
                    rows=early+list(range(37,46))
                    for a,b,c in [('AB','CD','left_to_right'),('CD','AB','right_to_left')]:
                        M=[[ans[j][k] for k in a] for j in rows]
                        ok=all(reconstruct(M,[ans[j][k] for j in rows]) for k in b)
                        self.assertEqual(cell[c]['possible'],ok)
                        if ok:
                            for k,f in cell[c]['formula'].items():
                                for j in rows:
                                    self.assertEqual(ans[j][k],sum(Fraction(v)*ans[j][i]
                                                                  for i,v in f.items()))
                        else:
                            target=cell[c]['target']
                            bags=cell[c]['template']['worlds']
                            vals=lambda k:[sum(v*ans[int(j)][k] for j,v in g.items()) for g in bags]
                            self.assertTrue(all(len(set(vals(k)))==1 for k in a))
                            self.assertEqual(len(set(vals(target))),2)

    def test_zero_and_input(self):
        common=dict(start={},move={},outputs={'x':{}},left=[],right=['x'])
        self.assertEqual(tailspace.solve(common)['density']['equal'],'1')
        for invalid in (dict(common,left=['x','x']),dict(common,right=[]),
                        dict(common,outputs={}),dict(common,move=None),
                        dict(common,cost={'x':-1}),dict(common,goal={})):
            with self.assertRaises(ValueError):
                tailspace.solve(invalid)


if __name__=='__main__':
    unittest.main()
