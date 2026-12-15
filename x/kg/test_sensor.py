"""Independent rational and exhaustive tests for learned readings."""
from fractions import Fraction
from itertools import combinations
from random import Random
import unittest,json
from pathlib import Path

import blind
import sensor
import tilings
import histogram


def rank(rows):
    if not rows:
        return 0
    a=[list(map(Fraction,x)) for x in rows]
    r=0
    for j in range(len(a[0])):
        if (p:=next((i for i in range(r,len(a)) if a[i][j]),None)) is None:
            continue
        a[p],a[r]=a[r],a[p]
        for i in range(r+1,len(a)):
            v=a[i][j]/a[r][j]
            a[i]=[x-v*y for x,y in zip(a[i],a[r])]
        r+=1
    return r


def accept(data,f):
    changed=False
    distinct=True
    for d in data:
        names=list(d['rows'])
        readings=sorted(set().union(*(v.keys() for v in d['rows'].values())))
        old=[[d['rows'][i].get(k,0) for i in names] for k in readings]
        keys=[d['key'][i] for i in names]
        t=[d['goal'][i] for i in names]
        v=[f(k) for k in keys]
        if rank(old)==rank(old+[t]):
            continue
        if rank(old+[v])!=rank(old+[v,t]):
            return False,False
        changed=True
        native=[a for a in old+[t] if len(set(zip(keys,a)))==len(set(keys))]
        distinct &= rank(native+[v])>rank(native)
    return True,changed and distinct


class TestSensor(unittest.TestCase):
    def test_joint(self):
        rng=Random(514)
        for i in range(78):
            domains=[]
            for _ in range(rng.randint(1,3)):
                n=rng.randint(1,6)
                vals=range(rng.randint(0,3))
                rows={str(i):{str(k):rng.randint(-1,1) for k in vals} for i in range(n)}
                cat={i:rng.randrange(-2,3) for i in rows}
                target={i:rng.randrange(2) for i in rows}
                domains.append(dict(rows=rows,key=cat,goal=target))
            inp=dict(domains=domains,periods=[2,3])
            out=blind.run(dict(op='sensor',args=[inp]))
            for p,res in zip([None,2,3],[out['bits']]+out['periods']):
                code=lambda j:j if p is None else j%p
                keys=sorted(set(map(code,out['keys'])))
                ok,additional=[],[]
                for r in range(len(keys)+1):
                    for active in combinations(keys,r):
                        a,b=accept(domains,lambda k:int(code(k) in active))
                        if a:
                            ok.append(list(active))
                        if b:
                            additional.append(list(active))
                for opt,truth in [(res,ok),(res['outside'],additional)]:
                    self.assertEqual(len(truth),opt['total'])
                    if truth:
                        self.assertEqual(opt['selected'],truth[0])
            for _ in range(4):
                f={k:rng.randrange(-4,5) for k in out['keys']}
                value=lambda row:sum(x*f[k] for k,x in row)
                a=not any(map(value,out['zero'])) and all(map(value,out['nonzero']))
                b=a and bool(out['nonzero']) and all(any(map(value,g)) for g in out['outside'])
                self.assertEqual((a,b),accept(domains,lambda k:f[k]))

    def test_widen(self):
        root=Path(__file__).resolve().parents[2]/'experiments/X51'
        for name,count in [('key-input',8),('joined-input',0)]:
            data=json.loads((root/(name+'.json')).read_bytes())
            r=sensor.solve(data)
            self.assertEqual(r['bits']['outside']['total'],count)
            self.assertEqual(r['outside_possible'],bool(count))
            self.assertEqual(sensor.solve(dict(data,skip_bits=True))['periods'],r['periods'])
        for bad in [dict(domains=[]),dict(data,periods=[-1]),dict(data,skip_bits=3)]:
            with self.assertRaises(ValueError):
                sensor.solve(bad)


class TestHistograms(unittest.TestCase):
    def test_extra(self):
        rng=Random(515)
        for _ in range(105):
            m=rng.randint(2,8)
            h,j=rng.randrange(m),rng.randrange(m)
            z=rng.choice([-1,-2,'-3/2','-1/3'])
            extra={str(k):[rng.randrange(-1,2) for _ in range(m)] for k in range(rng.randrange(5))}
            result=blind.run(dict(op='histogram',args=[dict(m=m,h=h,j=j,z=z,globals=extra)]))
            shapes=tilings.parts(m,m)
            raw=tilings.columns(shapes,[(h,Fraction(1),0,0),(j,Fraction(z),0,0)])
            old=[[row.get(w,0) for w in shapes] for row in raw.values()]
            ind=[[int(len(w)==k) for w in shapes] for k in range(1,m+1)]
            self.assertEqual(result['dimension'],rank(old+ind)-rank(old))
            trial=old+[[f[len(w)-1] for w in shapes] for f in extra.values()]
            self.assertEqual(result['possible'],rank(trial+[ind[0]])==rank(trial))
            if result['possible']:
                rem=[int(len(w)==1)-sum(Fraction(c)*extra[k][len(w)-1]
                     for k,c in result['using'].items()) for w in shapes]
                self.assertEqual(rank(old+[rem]),rank(old))
            else:
                v=result['contrast']
                self.assertTrue(v['1'])
                for f in extra.values():
                    self.assertFalse(sum(f[int(k)-1]*a for k,a in v.items()))

    def test_mark_and_syntax(self):
        for h,j,ok in [(4,1,False),(4,2,True),(5,1,True)]:
            data=dict(m=7,reads=[dict(through=h),dict(through=j,above=3)])
            self.assertEqual(blind.run(dict(op='tilings',args=[data]))['possible'],ok)
        v=tilings.solve(dict(m=3,reads=[dict(through=0,moment=1)],target={'1,1,1':3,'2,1':2,'3':1}))
        self.assertTrue(v['possible'])
        for bad in [dict(m=0,reads=[]),dict(m=2,reads=[dict(through=3)]),dict(m=2,reads=[],target={'1':2})]:
            with self.assertRaises(ValueError):
                tilings.solve(bad)
        for bad in [dict(m=3,h=0,j=1,z=1),dict(m=3,h=3,j=3,z=-1),dict(m=3,h=1,j=1,z=-1,globals={'x':[1]})]:
            with self.assertRaises(ValueError):
                histogram.solve(bad)


if __name__=='__main__':
    unittest.main()
