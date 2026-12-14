from fractions import Fraction as Q
from itertools import product
from math import gcd,isqrt,prod
import unittest
from trial import HERE,STRIPS,array,edges,first,prime,read,weave
import cube
import proof
from response import analyze,dot,probe,request
from collision import report


class Checks(unittest.TestCase):
    def test_trial(self):
        f=first()
        self.assertEqual((f['by_strip'],len(f['conflicts']),sum(f['truth'])),([16,24,16],7,8))
        _,_,data=array()
        # Independent paired-divisor enumeration on the small M53 data.
        src=read(HERE/'../X26/rows.json')
        from paired import factors
        d=[(n,None,factors(n)) for n in src['rows']]
        self.assertEqual(edges(d,src['bound']),weave.pairs(src['rows'],src['bound'],STRIPS))
        self.assertTrue(all(gcd(n,515)==1 for n,_,_ in data))

    def test_claims(self):
        claims=proof.requests()
        cert=read(HERE/'proof.json')
        self.assertTrue(proof.verify(claims,cert))
        cert['order']['3'][0]=1
        self.assertFalse(proof.verify(claims,cert))
        cert=read(HERE/'proof.json')
        cert['divisor'][next(iter(cert['divisor']))]=1
        self.assertFalse(proof.verify(claims,cert))

    def test_bad_inputs(self):
        with self.assertRaises(ValueError):
            prime(2**64)
        with self.assertRaises(ValueError):
            cube.find(cube.cube(),1)
        with self.assertRaises(ValueError):
            cube.cube([3]*6)
        with self.assertRaises(ValueError):
            probe([[1,2]],[1])
        with self.assertRaises(ValueError):
            probe([[0.5]],[1])

    def test_probe(self):
        for A in ([],[[1,1,1]],[[2,1,0],[4,2,0],[0,2,1]],[[1,0,0],[0,1,0],[0,0,1]]):
            for t in product((0,1,Q(-3,2)),repeat=3):
                r=probe(A,t)
                if 'weights' in r:
                    w=list(map(Q,r['weights']))
                    for i in range(3):
                        self.assertEqual(dot(w,[row[i] for row in A]),t[i])
                else:
                    z=list(map(Q,r['movement']))
                    self.assertTrue(all(dot(row,z)==0 for row in A))
                    self.assertNotEqual(dot(t,z),0)
                    self.assertEqual(dot(t,z),Q(r['delta']))

    def test_response_request(self):
        r=request(dict(cells=[[1,1]],target=['3/2',0],actual=[1,-1]))
        self.assertEqual(r['actual'],dict(cells=['0'],invisible=True,delta='3/2'))
        self.assertEqual((r['uniform']['error'],r['minorant']['error']),('3/4','3/2'))
        self.assertEqual((r['uniform']['weights'],r['minorant']['weights']),(['3/4'],['0']))
        r=request(dict(cells=[[1,1]],target=[0,2],actual=[1,1]))
        self.assertFalse(r['actual']['invisible'])
        self.assertEqual(r['minorant']['error'],'2')
        r=request(dict(cells=[[1,-1]],target=[-1,0]))
        self.assertFalse(r['minorant']['feasible'])
        self.assertNotIn('uniform',request(dict(cells=[],target=[1,1])))
        with self.assertRaises(ValueError):
            request(dict(cells=[],target=[1.0]))
        with self.assertRaises(ValueError):
            request(dict(cells=[],target=[1],actual=[]))

    def test_all_divisors(self):
        for v in cube.cases():
            r=analyze(v)
            self.assertEqual([r[k]['rank'] for k in ('readings','cofactor','all_pairs',
                                                      'one_more','two_more')],[6,6,7,7,8])
            self.assertEqual((r['actual_F'],r['actual_joint']),(0,[1,-1]))
            delta={}
            for n,z in zip(v['rows'],r['prime_delta']):
                fs=[p for p in v['primes'] if n%p==0]
                self.assertEqual(prod(fs),n)
                for mask in product((0,1),repeat=len(fs)):
                    d=prod(p for p,b in zip(fs,mask) if b)
                    if d<=v['bound']:
                        key=d,min(p for p in fs if (n//d)%p==0)
                        delta[key]=delta.get(key,0)+z
            self.assertEqual((len(delta),set(delta.values())),(14,{0}))

    def test_all_positive_weights(self):
        c=read(HERE/'collision.json')
        self.assertEqual(c,report([a['N'] for a in c['data']]))
        self.assertEqual([(a['CC'],a['CB_before'],a['CB_after']) for a in c['data']],
                         [(4,0,0),(0,14,12)])
        self.assertEqual([isqrt(a['N']) for a in c['data']],[437448827]*2)


if __name__=='__main__':
    unittest.main()
