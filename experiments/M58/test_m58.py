"""Cross-check finite witnesses, including an independent five-vertex exhaustion."""
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
import json
import unittest
import numpy as np
from spectrum import HERE, spectral, det, J
from blind import raw_edges, clean_walk
from fiber import decode, OLD, ring
from weighted import form
from probes import score, audit
import joint


def data(name):
    return json.loads((HERE/(name+'.json')).read_text())


def independent(missing):
    # Directly score every 3^5 colouring, no induction on smaller patterns.
    # Only prune single- and two-vertex failures before the matrix product.
    E = list(combinations(range(5),2))
    inc = np.array([[v in e for v in range(5)] for e in E],dtype=np.int16)
    C = np.array(list(product(range(3),repeat=5)),dtype=np.int16)
    bi = np.array([C[:,i]!=C[:,j] for i,j in E],dtype=np.int16)
    outside = (C.T!=0).astype(np.int16)
    live = []
    tested = 0
    for degree in combinations_with_replacement([i for i in range(4) if i!=missing],5):
        allowed = [[w for w in range(4)
                    if all((degree[i]+degree[j]-m*w)%4!=missing for m in (1,2))]
                   for i,j in E]
        weights = np.array(list(product(*allowed)),dtype=np.int16)
        tested += len(weights)
        if not len(weights):
            continue
        take = np.all(weights@inc>0,axis=1) & np.any(weights%2!=0,axis=1)
        for group in np.array_split(weights[take],1+int(take.sum())//2048):
            ext = np.array(degree,dtype=np.int16)-group@inc
            all_values = (group@bi+ext@outside)%4
            for line in group[np.all(all_values!=missing,axis=1)].tolist():
                live.append((degree,line))
    return tested,live


class M58(unittest.TestCase):
    def test_two_trees(self):
        j = data('joint')
        self.assertFalse(set(joint.TREES[0])&set(joint.TREES[1]))
        for tree in joint.TREES:
            nodes = {0}
            for _ in range(6):
                for a,b in tree:
                    if a in nodes or b in nodes:
                        nodes.update((a,b))
            self.assertEqual(len(nodes),len(tree)+1)
        # Direct F2 determinants, independently of the colour-based enumeration.
        digits = np.array(list(product(range(4),repeat=7)))
        V = np.stack((digits%2,digits//2),axis=-1)
        V = V[(V.sum(axis=1)==4).all(axis=1)]
        g = (V.sum(axis=2)==0).sum(axis=1)
        scores = [sum((V[:,x,0]*V[:,y,1]-V[:,x,1]*V[:,y,0])**2 for x,y in tree)%4
                  for tree in joint.TREES]
        grid = np.zeros((4,4,4),int)
        np.add.at(grid,(g,*scores),1)
        self.assertEqual(grid.tolist(),j['by_pairs'])
        for code,word in j['scalar_imitation'].items():
            a,b = map(int,code)
            w = tuple(map(int,word))
            self.assertEqual(joint.counts(w),(4,4))
            self.assertNotIn(0,w)
            x,y = joint.pair(w)
            self.assertEqual((a*(x-2)+b*(y-2))%4,0)
        self.assertEqual(sum(r['forced'] for r in j['trials']),390)
        for r in j['trials']:
            n = r['N']
            sites = r['example']['rows']
            v = tuple(int(not ring.prime(x))+2*int(not ring.prime(n-x)) for x in sites)
            self.assertEqual((v.count(0),joint.counts(v),joint.pair(v)),(2,(4,4),(2,2)))

    def test_decorated(self):
        for rec in data('weighted')['local']:
            r = rec['missing']
            count,live = independent(r)
            self.assertEqual(count,{1:461133,2:32584}[r])
            self.assertEqual(len(live),rec['active'])
            self.assertEqual(sha256(json.dumps(sorted(live),separators=(',',':')).encode()).hexdigest(),
                             rec['sha256'])
            self.assertTrue(all(form(5,w) for _,w in live))

    def test_compressed_margins(self):
        j = data('joint')
        w = np.array(list(product(range(4),repeat=7)))
        v,h = w%2,w//2
        keep = np.ones(len(w),bool)
        for tree in joint.TREES:
            keep &= sum((v[:,i]*h[:,k]-v[:,k]*h[:,i])**2 for i,k in tree)%4==2
        x,y = v[keep].sum(axis=1),h[keep].sum(axis=1)
        g = (w[keep]==0).sum(axis=1)
        self.assertEqual(int((g==0).sum()),60)
        tests = dict(total=x+y==8,parity=(x%2==0)&(y%2==0),one=x==4,
                     mod8=(x+4*y)%8==4,mod12=(x+4*y)%12==8)
        for name,mask in tests.items():
            self.assertEqual(np.bincount(g[mask],minlength=8).tolist(),j['margins'][name])
        for bad,(m,a,b) in zip((g==0,g!=2),j['minimum_modulus_a_b']):
            self.assertTrue(np.all((a*(x[bad]-4)+b*(y[bad]-4))%m))
            for d in range(1,m):
                for u,v in product(range(d),repeat=2):
                    self.assertIn(0,(u*(x[bad]-4)+v*(y[bad]-4))%d)
        self.assertEqual(sum(len(r['mod8_extra']) for r in j['trials']),164)
        self.assertEqual(sum(r['mod8_extra_above_single'] for r in j['trials']),80)

    def test_every_switch(self):
        a = np.array(list(product(range(4),repeat=5)))
        V = np.stack((a%2,a//2),axis=-1)
        for s in range(2,6):
            for mask,eta in product(range(1<<(s-1)),(1,-1)):
                sign = [i for i in range(s) if (mask>>i)&1]
                q = score(V,s,eta,sign)
                audit(V,s,q,eta,sign)
                bad = (2+(3 if s%2 else 0)*eta)%4
                self.assertEqual(set(q[np.all(a>0,axis=1)].tolist()),set(range(4))-{bad})
        e = score(V,5)
        self.assertEqual(set(e.tolist()),set(range(4)))

    def test_unweighted(self):
        q = data('mod4')
        self.assertEqual(q['five']['5'],[1])
        self.assertEqual(q['five']['1'],[3])
        self.assertEqual([len(x['terminal'][0]['no_isolates']) for x in q['patterns']],[2,2,0])

    def test_fiber(self):
        f = data('fiber')
        self.assertEqual([sum(len(d)==j for d in f['lifts'].values()) for j in range(3)],[36,36,9])
        self.assertEqual(sum(len(x['candidates'])==1 for x in f['audit']),8)
        self.assertEqual(f['census']['standard_tables'],88466)
        for n in json.loads((OLD/'scan.json').read_text()):
            for hit in n['hits']:
                e = np.array(ring.inverse(ring.raw_tables(n['N'],hit['rows'])))
                z = e.reshape(1,4,3,3)
                self.assertEqual(spectral(z).tolist(),[[10,-1,2]])
                self.assertIn(next(i for r in hit['rows'] for i,x in enumerate(r)
                                   if x==hit['actual'][0][0]),decode(z[0]))
                self.assertEqual(np.prod(det(z)),2)

    def test_equal_frequency_switches(self):
        f = data('fiber')
        old = json.loads((OLD/'glue.json').read_text())
        first = f['audit'][0]['switches']
        self.assertEqual(set(first),set(old))
        for key,row in first.items():
            self.assertEqual('0' in row['G'],old[key]['rows'] is not None)
        for k in ('0101','1010'):
            self.assertEqual(first[k]['G'],{'0':120})
        rows = [r for ex in f['audit'] for r in ex['switches'].values()]
        self.assertEqual([len(rows),sum(not r['G'] for r in rows),
                          sum(list(r['G'])==['0'] for r in rows)], [144,9,30])
        # All 64 representatives, including those absent from the arithmetic scan.
        from fiber import orbit,glue
        book = set(map(tuple,data('spectrum')['values']))
        seen = set()
        for key,_,_ in orbit(np.array(f['base'])):
            edge = np.array(key).reshape(4,9).tolist()
            E = np.array([glue.glued(edge,p) for p in product(range(2),repeat=4)]).reshape(16,4,3,3)
            M = E[:,0]@E[:,1]@E[:,2]@E[:,3]
            blocked = np.isin(det(M+np.eye(3,dtype=int))%7,[0,3,5])
            self.assertEqual(blocked.sum(),4)
            values = list(map(tuple,spectral(E)))
            self.assertEqual(blocked.tolist(),[s not in book for s in values])
            seen.update(values)
        self.assertEqual(seen,{tuple(r['spectrum']) for r in rows})

    def test_diagonal_and_lift(self):
        for mode,summary in data('audit').items():
            f = summary['first']
            rows = [[ring.ALPH.index(x) for x in w] for w in f['lift']]
            self.assertEqual(ring.edge_counts(rows,3),f['edges'])
            n = f['N']
            F = np.array([[[[1,int(not ring.prime(x)),int(ring.prime(n-x))] for x in row]
                           for row in f['rows']]])
            self.assertEqual((J@raw_edges(F)@J.T).reshape(4,9).tolist(),f['edges'])
            self.assertEqual(clean_walk(F)[0].tolist(),f['diagonal'])
            self.assertLess(min(f['diagonal']),0)
            G = np.array([[[(1,int(x!=0),int(x==1)) for x in row] for row in rows]])
            self.assertTrue(np.all(clean_walk(G)>=0))
            self.assertTrue(np.array_equal(raw_edges(F),raw_edges(G)))

    def test_fixed(self):
        blind = data('blind')
        self.assertEqual(blind['plan_sha256'],sha256((HERE/'plan.json').read_bytes()).hexdigest())
        for mode in ('ordered','ap'):
            total = data('audit')[mode]['counts']
            for metric in blind['data'][0][mode]['original']:
                self.assertEqual(total[metric],sum(r[mode]['original'][metric] for r in blind['data']))
        probes = data('probes')
        self.assertEqual(len(probes),16)
        self.assertEqual(sum(x['tests'][0]['hits'] for x in probes),11563)
        self.assertEqual(sum(x['tests'][0]['new_after_single'] for x in probes),5129)


if __name__=='__main__':
    unittest.main()
