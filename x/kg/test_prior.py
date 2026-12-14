"""Replay literature retrieval and the finite identities used by X23."""
import importlib.util
import json
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path
import tempfile
import unittest

import atlas
import prior


class Retrieval(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp=tempfile.TemporaryDirectory()
        cls.db=atlas.connect(cache=cls.tmp.name)

    @classmethod
    def tearDownClass(cls):
        cls.db.close()
        cls.tmp.cleanup()

    def search(self,term,k=5):
        return prior.lookup(self.db,term,k)

    def test_merge_versions_keep_trace(self):
        for name in ('1702.05574','arXiv:1702.05574v3','https://arxiv.org/abs/1702.05574v1',
                     'https://arxiv.org/pdf/1702.05574.pdf#page=24','doi:10.48550/arXiv.1702.05574'):
            row=self.search(name)
            self.assertEqual(row['works'][0]['key'],'arxiv:1702.05574')
            self.assertEqual(row['readings'][0]['id'],'paper:PSW-recovery')
            self.assertIn('fact:X23-rank.PSW',{r['id'] for r in row['facts']})
            self.assertTrue(any('v3#page=24' in x for x in row['works'][0]['spellings']))
        self.assertEqual(prior.canonical('arXiv:math/0405581v2'),'arxiv:math/0405581')
        self.assertEqual(prior.canonical('https://doi.org/10.1111/A.1#p3'),'doi:10.1111/a.1')
        self.assertEqual(prior.canonical('https://arxiv.org/abs/2402.11884)／'),'arxiv:2402.11884')
        self.assertFalse(self.search('arXiv:9900.00000')['matched'])

    def test_different_providers(self):
        ax=self.search('2611.00118',1)
        md=self.search('https://mathdb.com/abs/2611.00118',1)
        self.assertNotEqual(ax['works'][0]['id'],md['works'][0]['id'])
        self.assertEqual(ax['facts'][0]['relation'],'rejected')
        self.assertEqual(ax['readings'][0]['id'],'paper:AX-2611-geometry')
        self.assertEqual(md['readings'][0]['id'],'paper:MathDB-PP-residues')
        self.assertEqual(prior.canonical('https://hexagonmath.org/pdf/2611.01207v1#page=3'),
                         'hexagon:2611.01207')

    def test_alias_and_boundaries(self):
        row=self.search('arXiv:1111.0492v1')
        self.assertEqual(row['readings'][0]['id'],'paper:KLP-uniform')
        self.assertIn('fact:X23-trade.pair',{f['id'] for f in row['facts']})
        self.assertNotIn('fact:X23-rank.PSW',{f['id'] for f in row['facts']})
        row=self.search('2402.11884')
        self.assertTrue({'text','abstract'} <= {p['access'] for p in row['readings']})
        self.assertIn('boundary',{f['relation'] for f in row['facts']})

    def test_topic_and_graph_entrypoints(self):
        for term in ('随机截断','Meixner','il:4abfd1','f2cab7','rev:MXpower','task:escape','M53'):
            row=self.search(term)
            self.assertIn(row['facts'][0]['relation'],('same','implied'),term)
            self.assertTrue(row['facts'][0]['map'])
        self.assertIn('find:FM-II17',{r['id'] for r in self.search('2407.14368')['local']})
        self.assertIn('fact:X23-rank.cutoff',atlas.source_map(self.db,'rev:MXpower')['comparisons']['rev:MXpower'])
        task=next(t for t in atlas.records('x/kg/projects.jsonl') if t['id']=='escape')
        self.assertIn('paper:PSW-recovery',prior.brief(self.db,task,3)['papers'])

    def test_export_and_history(self):
        data=prior.export(self.db)
        self.assertEqual(data['counts']['locations'],sum(w['locations'] for w in data['works']))
        self.assertEqual(len(data['facts']),data['counts']['facts'])
        self.assertEqual(len(data['readings']),data['counts']['cards'])
        self.assertTrue(all(w['traces'] for w in data['works']))
        self.assertTrue(any(w['key'].startswith('inventory:') for w in data['works']))
        self.assertTrue(any(r['id']=='ref:propagation-sources' for r in self.search('ref:propagation-sources')['local']))
        self.assertIn(('fact:X23-rank.PSW','documented-by','paper:PSW-recovery'),data['links'])

    def test_old_survey_needs_no_retranscription(self):
        paper=self.search('1706.03668')
        self.assertTrue(any(r['at'].startswith('experiments/M55/PRIOR.md#L')
                            and '1706.03668' in r['context'] for r in paper['local']))
        self.assertIn('ref:experiments/M55/PRIOR.md',{r['id'] for r in self.search('M55')['local']})

    def test_validate_maps_and_corrections(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            path=root/'x/kg/surveys/a.json'
            path.parent.mkdir(parents=True)
            record=atlas.obj('x/kg/surveys/X23-rank.json')
            fact=record['facts'][0]
            fact['supersedes']='fact:'+record['id']+'.'+fact['id']
            path.write_text(json.dumps(record))
            with self.assertRaisesRegex(ValueError,'cyclic correction'):
                prior.load_sheets(root,lambda *a:None,lambda *a:None)
            del fact['map']
            path.write_text(json.dumps(record))
            with self.assertRaisesRegex(ValueError,'variable map'):
                prior.load_sheets(root,lambda *a:None,lambda *a:None)


class RankResponse(unittest.TestCase):
    def test_identities(self):
        spec=importlib.util.spec_from_file_location('escape',atlas.ROOT/'experiments/M53/escape.py')
        m53=importlib.util.module_from_spec(spec)
        spec.loader.exec_module(m53)
        for M in range(1,10):
            for c in (Q(3,2),Q(5,4),Q(9,8)):
                w=m53.weights(M+2,c)
                p=1/c**2
                for j in range(24):
                    psw=sum((-1)**r*comb(j,r)*sum(w[r:]) for r in range(j+1))
                    self.assertEqual(psw,m53.response(j,w))
                    if j:
                        meixner=sum(comb(M,i)*comb(j-1,i)*(1-1/p)**i for i in range(min(M,j-1)+1))
                        self.assertEqual(psw,p**M*meixner)

    def test_poisson_tail_and_cost(self):
        # Remove the common exp(-lambda). At fixed j the full response terminates.
        for X in (1,2,4,8):
            M=4*X
            for b in (Q(1,16),Q(3,25),Q(1249,10000)):
                lam=2*b*X
                m53_xi=(1-8*b)/4
                self.assertGreater((1-m53_xi)**2,8*b*(1+m53_xi))
                self.assertLess(lam/M,Q(1,16))
                # e < 3, hence U² (e/16)^(4X) <= [9 (3/16)^4]^X.
                self.assertLess(9*Q(3,16)**4,1)
                w=[lam**i/factorial(i) for i in range(2*M+2)]
                for r in range(M+1):
                    self.assertLessEqual(sum(w[r:M+1]),w[r]*sum(w))
                for j in range(1,2*M+2):
                    full=sum(comb(j-1,i)*(-lam)**i/factorial(i) for i in range(j))
                    kept=sum((-1)**r*comb(j,r)*sum(w[r:M+1]) for r in range(min(j,M)+1))
                    # Discarded depths >=j have zero response for positive rank.
                    self.assertLessEqual(abs(full-kept),2**j*sum(w[M+1:j]))


if __name__=='__main__':
    unittest.main()
