"""Search the full 20-predicate menu space independently by actual answers."""
from itertools import combinations
from random import Random
import unittest

from test_pivotal import masks,antichains,abstract
import observer
import pivotal
import unioncode


def check_all():
    states=masks(3)
    families=list(antichains(states))
    # Each bit names a pair of starting states distinguished by a continuation.
    pairs=list(combinations(states,2))
    moves=[list(abstract(3,f)) for f in families]
    separated=[sum(1<<i for i,(a,b) in enumerate(pairs) if g[0][a]!=g[0][b]) for g in moves]
    # Visit all 2^20 selections, no pruning by cuts or by the synthesis.
    best={}
    def add(i,key,seq):
        if i==len(families):
            if key not in best or len(seq)<len(best[key]):
                best[key]=seq
            return
        add(i+1,key,seq)
        add(i+1,key|separated[i],seq+[i])
    add(0,0,[])
    complete=0
    counts=0
    for key,choice in best.items():
        menu=observer.Menu([families[i] for i in choice])
        assert len(choice)==len(menu.layers)
        assert all(a<b for a,b in zip(menu.chain,menu.chain[1:]))
        for v in states:
            inputs=[any(p<=v for p in f) for f in menu.paths]
            actual=menu.evaluate(menu.layers,v)
            assert menu.execute(menu.encode,menu.cuts,v)[0]==actual
            assert menu.execute(menu.decode,menu.layers,v)[0]==inputs
        obtained=0
        for i,(a,b) in enumerate(pairs):
            if any(menu.evaluate(menu.layers,a|s)!=menu.evaluate(menu.layers,b|s) for s in states):
                obtained|=1<<i
        assert obtained==key
        prev=None
        for t in range(4):
            book=unioncode.Code(menu,t)
            eq={}
            for s in states:
                v=s&menu.atoms
                k=tuple(moves[i][t][s] for i in choice)
                a=book.pack(v)
                assert eq.setdefault(k,a['bits'])==a['bits']
                assert menu.close(v,t)==book.unpack(a)
                for x in menu.atoms:
                    assert book.step(a,['add',x])==book.pack(v|{x})
                    if t:
                        assert book.step(a,['erase',x],prev)==prev.pack(v-{x})
            assert len(set(eq.values()))==len(eq)==book.size
            prev=book
            counts+=1
        complete+=1
    return dict(variables=3,predicates=len(families),menus=1<<len(families),
                equivalences=complete,prices=counts)


class Observer(unittest.TestCase):
    def test_all(self):
        self.assertEqual(check_all()['menus'],1<<20)

    def test_each_scalar(self):
        for paths in antichains(masks(4)):
            m=pivotal.Memory(paths)
            for t in range(5):
                b=unioncode.Code(m,t)
                self.assertEqual(m.size(t),b.size)
                self.assertEqual(m.count()['cuts'],b.generators)
                for a in masks(4):
                    v=a&m.atoms
                    self.assertEqual(m.close(v,t),b.unpack(b.pack(v)))

    def test_nested(self):
        groups=dict(one=[[0],[1]],two=[[0],[1],[2]],a=[[0]],b=[[1]],c=[[]],d=[])
        b=observer.Menu(groups)
        self.assertEqual(b.header()['minimum'],2)
        self.assertEqual(b.header()['irreducible'],3)
        for a in masks(3):
            self.assertEqual(b.evaluate(b.cuts,a),b.execute(b.decode,b.layers,a)[0])
            self.assertEqual(b.evaluate(b.layers,a),b.execute(b.encode,b.cuts,a)[0])

    def test_joint(self):
        # Includes nonsingleton redundant cuts and constant answers.
        rng=Random(34)
        states=masks(5)
        for _ in range(34):
            groups=[rng.sample(states,rng.randrange(9)) for _ in range(6)]
            menu=observer.Menu(groups)
            for a in states:
                direct=[any(p<=a for p in g) for g in groups]
                self.assertEqual(direct,menu.execute(menu.decode,menu.layers,a)[0])
                self.assertEqual(menu.evaluate(menu.layers,a),menu.execute(menu.encode,menu.cuts,a)[0])
            for t in (0,1,2):
                b=unioncode.Code(menu,t)
                fixed={s for s in states if s<=menu.atoms and s==menu.close(s,t)}
                self.assertEqual(b.size,len(fixed))

    def test_code_identity(self):
        groups={'a':[[0],[1]],'b':[[0]]}
        req=dict(start=[1],t=2,ops=[['add',0],['erase',1],['erase',0]])
        rows=unioncode.solve(groups,req)
        self.assertEqual([r['answer'] for r in rows],[
            dict(a=True,b=False),dict(a=True,b=True),dict(a=True,b=True),dict(a=False,b=False)])
        suffix=unioncode.solve(groups,dict(packet=rows[1]['packet'],ops=req['ops'][1:]))
        self.assertEqual(suffix,rows[1:])
        for wrong in [dict(t=-1),dict(t=1,packet=rows[1]['packet']),
                      dict(start=[1],packet=rows[0]['packet']),dict(start=[88]),
                      dict(ops=[['add',1]]),dict(start=[],ops=[['erase',1]])]:
            with self.assertRaises(ValueError):
                unioncode.solve(groups,wrong)

    def test_switch_questions(self):
        # One AND with arbitrary future insertions can inspect either bit.
        # The three immediate labels on the right have the same future code.
        joint={'both':[[0,1]]}
        many={'left':[[0]],'right':[[1]],'either':[[0],[1]]}
        for t in (0,1,2):
            for a in masks(2):
                old=unioncode.solve(joint,dict(start=sorted(a),t=t))[0]
                updates=[['add',1]]+[['erase',0]]*t
                prev=unioncode.solve(many,dict(packet=old['packet'],ops=updates))
                new=unioncode.solve(many,dict(start=sorted(a),t=t,ops=updates))
                self.assertEqual(prev,new)
                self.assertEqual(prev[0]['answer']['either'],bool(a))
                self.assertEqual(old['answer']['both'],len(a)==2)
                for other in ({'either':[[0],[1]]},{'both':[[1,2]]}):
                    with self.assertRaises(ValueError):
                        unioncode.solve(other,dict(packet=old['packet']))

    def test_address_types(self):
        self.assertEqual(observer.Menu([[]]*12).names,list(map(str,range(12))))
        for bad in (['abc'],{'x':['ab']},[[[True]]],[[['']]],[[[0]],[['0']]]):
            with self.assertRaises(ValueError):
                observer.Menu(bad)
        for a in ('xy',{'x':True},[[1]],[True]):
            with self.assertRaises(ValueError):
                observer.solve([[['x','y']]],{'at':a})
        for v in ([],{},None):
            with self.assertRaises(ValueError):
                unioncode.solve([],dict(packet=v))


if __name__=='__main__':
    unittest.main()
