"""Small formal fixtures. No database of prime pairs and no search over N."""
import unittest
from collections import Counter
from itertools import product

from atlas import obj
from shift import erase, blind, ladder, margins, winding, upper
from boundary import compare, archived
from signals import PAIRS, compile_test, extract, hit, shadow
from atlas import dataset
from logic import Context


def patch_state(x,move,cap,r):
    row,diag,col = margins({(p,s):v for p,s,v in move},r)
    assert not any(row.values()) and not any(diag.values())
    # A single alternating simple cycle, not two disjoint cycles in one step.
    seen = {move[0][0]}
    graph = {}
    for p,s,v in move:
        assert v in (-1,1)
        t = ('t',p+r*s)
        graph.setdefault(p,[]).append(t)
        graph.setdefault(t,[]).append(p)
        x[p,s] += v
        assert 0<=x[p,s]<=cap[p,s]
    todo = list(seen)
    while todo:
        u = todo.pop()
        assert len(graph[u])==2
        for v in graph[u]:
            if v not in seen:
                seen.add(v)
                todo.append(v)
    assert len(seen)==len(graph)
    return col


class Shift(unittest.TestCase):
    def test_slope(self):
        for labels in [[1,3,6],[3,33,45],[0,11,34]]:
            unit,z = winding(labels)
            self.assertEqual(sum(unit),0)
            self.assertEqual(sum(u*v for u,v in zip(labels,unit)),0)
            self.assertEqual(sum(u*z[v] for u,v in zip(unit,labels)),1)

    def test_three_outcomes(self):
        data = obj('x/kg/split.json')
        for target,kind in [(3,'cut'),(6,'winding'),(8,'erasable')]:
            item = blind(dict(data,target=target))
            self.assertEqual(item.get('stage',item['status']),kind)
            if kind=='erasable':
                self.assertFalse(any(p+3*s==target for p,s,_ in item['end']))
                continue
            price = lambda p,s:item['row'][p]+item['column'][s]+item['diagonal'][p+s]
            cost = sum(u*max(price(p,s),0) for p,s,u in data['capacities'] if p+3*s!=target)
            total = sum(w*item[a][v] for a,b in [('row','rows'),('column','columns'),
                                                   ('diagonal','diagonal')] for v,w in data[b])
            self.assertEqual(total-cost,item['gap'])
            self.assertLessEqual(item['l1'],item['original_l1'])
            self.assertEqual(item['lower_integer'],1)

    def test_debt(self):
        data = obj('x/kg/borrow.json')
        item = blind(data)
        self.assertEqual(item['peak_on_path'],1)
        cap = {(p,s):u for p,s,u in data['capacities']}
        x = dict.fromkeys(cap,0)
        x.update({(p,s):w for p,s,w in item['reconstructed']})
        old = margins(x,data['r'])
        debt = 0
        for step in item['steps']:
            for _ in range(step['repeat']):
                for move,z in zip(step['cycles'],step['charges']):
                    change = patch_state(x,move,cap,data['r'])
                    self.assertEqual([change[s] for s in item['columns']],[z*u for u in item['unit']])
                    debt += z
                    self.assertLessEqual(abs(debt),1)
        self.assertEqual(margins(x,data['r']),old)
        self.assertFalse(any(n for (p,s),n in x.items() if p+15*s==136))
        with self.assertRaises(ValueError):
            blind(dict(data,columns=[[7,3],[9,4],[11,4]]))

    def test_small_box_against_all_binary_tables(self):
        cells = [(p,s) for p in (0,1,2) for s in (0,1,2)]
        def key(x):
            return tuple(tuple(sorted(m.items())) for m in margins(x,1))
        fibers = {}
        for vec in product((0,1),repeat=len(cells)):
            x = dict(zip(cells,vec))
            fibers.setdefault(key(x),[]).append(x)
        for group in fibers.values():
            initial = group[0]
            result = erase([[p,s,w,1] for (p,s),w in initial.items()],1,[2],2)
            minimum = min(sum(w for (p,s),w in x.items() if p+2*s==2) for x in group)
            self.assertEqual(result['status']=='erasable', minimum==0)
            self.assertLessEqual(result.get('lower_integer',0),minimum)

    def test_mirrors(self):
        for k,gates,peak in [(2,[],1),(9,[],8),(9,[2,4,6],2),(9,[1,5],4),(9,list(range(1,8)),1)]:
            t = ladder(k,gates)
            x = {(p,s):w for p,s,w,_ in t['cells']}
            cap = {(p,s):u for p,s,_,u in t['cells']}
            old = margins(x,1)
            potential = 0
            high = 0
            for step in t['steps']:
                change = patch_state(x,step['change'],cap,1)
                self.assertEqual([change[s] for s in t['columns']],[step['charge']*z for z in t['unit']])
                potential += step['charge']
                high = max(abs(potential),high)
            self.assertEqual(old,margins(x,1))
            self.assertEqual(high,peak)
            self.assertEqual(high,t['peak'])
            self.assertEqual(sorted([p,s] for (p,s),v in x.items() if v),t['end'])
            self.assertEqual(x[1,0],1)

    def test_complement(self):
        data = obj('x/kg/split.json')
        bound = upper(data)
        self.assertEqual(bound['target_capacity'],2)
        self.assertEqual(bound['upper_integer'],1)
        self.assertEqual(upper(dict(data,target=8))['upper_integer'],2)

    def test_survival(self):
        from math import exp
        trace = compare([['all',10,7],['mid',8,6],['rest',3,2]])
        self.assertAlmostEqual(exp(sum(t['log_gain'] for t in trace[1:])),trace[-1]['ratio'])
        self.assertAlmostEqual(trace[0]['mean']*trace[-1]['ratio'],2/3)
        self.assertEqual(archived()['beta'],'1/4')
        with self.assertRaises(ValueError):
            compare([['a',10,2],['b',5,3]])
        ctx = Context(*dataset(),assume=['fixed-6/25','rough-positive','mean-under-3/4','log-budget'])
        self.assertIn('gb',ctx.active())
        self.assertNotIn('G00',ctx.active())

    def test_control_tapes(self):
        n = 14400
        offsets = [6,12,18,24]
        tape = shadow(n,30,3,4,offsets)
        for i,key in enumerate(['with_pairs','without_pairs']):
            words = Counter()
            support = {x+j*d for x,d,count in tape[key] for j in range(count)}
            for x in support:
                for j,d in enumerate(offsets):
                    words[x+d] |= 1<<j
                    words[n-x+d] |= 1<<(4+j)
            counts = [sum(bool(m & (1<<a | 1<<b)) for m in words.values()) for a,b in PAIRS]
            self.assertEqual(counts,tape['shared_edge_counts'])
            self.assertEqual(sum(hit(m)==10 for m in words.values()),tape['bin10'][i])
            self.assertEqual(sum(n-x in support for x in support),tape['ordered_centres'][i])

    def test_new_guards(self):
        data = dataset()
        for given in [['positive-filter','true-shifts'],
                      ['rough-N','disjoint-bands','valid-margins','positive-budget']]:
            active = Context(*data,n=100,assume=given).active()
            self.assertIn('gb',active)
            self.assertNotIn('G00',active)
        with self.assertRaises(ValueError):
            Context(*data,n=4,assume=['true-shifts','bin-ten'])
        self.assertIn('missing-ten',Context(*data,n=100,worlds=['W4'],assume=['true-shifts']).active())

    def test_absent_pair(self):
        data = compile_test()
        self.assertEqual([m for m in range(256) if hit(m)==10],[17,34,68,136])
        self.assertFalse(any(a+4==b for a,b in data['edges']))
        a,b = data['controls']
        self.assertEqual(a['edge_counts'],b['edge_counts'])
        self.assertNotEqual(a['histogram'],b['histogram'])
        self.assertLess(extract({10:1,20:1})['minorant_numerator'],0)
        with self.assertRaises(ValueError):
            extract({5:1})


if __name__ == '__main__':
    unittest.main()
