"""Audit the saved witnesses using the standard library only."""
import json
from pathlib import Path
import subprocess
import sys
import unittest

import five
import glue
import ring


def data(name):
    return json.loads(Path(__file__).with_name(name+'.json').read_text())


def decode(words, alphabet='LRD'):
    return ring.edge_counts([[alphabet.index(x) for x in word] for word in words],len(alphabet))


class Replay(unittest.TestCase):
    def test_exact(self):
        e = data('ring')['example']
        self.assertEqual(e['LRD'],ring.inverse(ring.raw_tables(e['N'],e['rows'])))
        self.assertEqual(e['actual'],[[1076381,3117923]])
        self.assertEqual(e['score'],13)
        self.assertEqual(data('ring')['bound'],ring.integral_bound())
        for i,words in enumerate(e['drop_edge']):
            rebuilt = decode(words)
            self.assertEqual([j for j in range(4) if rebuilt[j]!=e['LRD'][j]],[i])
        self.assertEqual(len(e['binary']),81)
        for key,words in e['binary'].items():
            self.assertEqual(decode(words,'01'),ring.binary_map(e['LRD'],tuple(map(int,key))))

    def test_local_words(self):
        forms = [ring.chsh(p,s) for p in ring.CODES for s in ring.SIGNS]
        for word in ring.CODES:
            table = ring.flat(ring.edge_counts([word],3))
            self.assertEqual(max(ring.dot(f,table) for f in forms),0)
        self.assertEqual(len(set(tuple(ring.ternary(p)) for p in ring.PERMS)),432)

    def test_identifications(self):
        X = data('ring')['example']['LRD']
        lifts = data('glue')
        self.assertEqual(len(lifts),16)
        self.assertEqual(sum(bool(x['rows']) for x in lifts.values()),12)
        for key,sample in lifts.items():
            view = glue.glued(X,tuple(map(int,key)))
            self.assertEqual(list(map(sorted,view)),list(map(sorted,X)))
            if sample['rows']:
                self.assertEqual(decode(sample['rows']),view)
            else:
                self.assertTrue(sample['I3']>10 or sample['chsh_excess']>0)
            if key.count('1')==1:
                self.assertTrue(sample['rows'])

    def test_scan(self):
        f = data('five')
        self.assertEqual((f['closed'],f['orbit_sizes']),(7632,[12]))
        self.assertEqual(five.match_vc(f['classes'][0]),f['VC_table_I'])
        counts = data('scan')
        self.assertEqual(sum(x['tested'] for x in counts),3209560)
        self.assertEqual([len(x['hits']) for x in counts],[0,1,0,1,1,6])
        for item in counts:
            for hit in item['hits']:
                h,k = hit['h'],hit['k']
                for x,y,z,t in hit['rows']:
                    self.assertEqual((y,z,t),(x+h,x+h+k,x+k))
                edges = ring.inverse(ring.raw_tables(item['N'],hit['rows']))
                i = f['VC_table_I'].index(hit['VC_table_I'])
                actual = five.relabel(edges,hit['permutation'])
                self.assertEqual(list(map(list,actual)),f['classes'][0][i])

    def test_pool(self):
        p = data('pool')
        self.assertEqual(decode(p['before_lift']),p['before'])
        self.assertEqual((p['before_max'],p['after_I3'],p['limit']),(30,78,60))
        self.assertEqual(p['forced'],len(p['actual']))
        self.assertEqual(p['forced'],6)
        self.assertEqual(p['max_excess_by_pairs'],[0,3,6,6,6])

    def test_prior_routes(self):
        root = Path(__file__).resolve().parents[2]
        for key,fact in [('3261a1','loop.tree'),('等频换名','glue.switch'),
                         ('quant-ph/0106024','loop.cglmp'),
                         ('10.1103/PhysRevResearch.2.033096','loop.vertices'),
                         ('PENG Bo','reads.power'),('20c26e','reads.hitting')]:
            with self.subTest(key=key):
                result = subprocess.check_output([sys.executable,'-B','x/kg','prior',key,'-k','8'],
                                                 cwd=root)
                self.assertIn('fact:M56-'+fact,{x['id'] for x in json.loads(result)['facts']})


if __name__=='__main__':
    unittest.main()
