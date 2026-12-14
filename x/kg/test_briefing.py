"""Check the two meanings of a sufficient observation and byte-limited replay."""
from contextlib import closing
from itertools import combinations
import random
import unittest

import atlas
import briefing
import cue
import options
import pages
import terms


def subsets(keys):
    for n in range(len(keys)+1):
        for u in combinations(keys,n):
            yield frozenset(u)


def minima(sets):
    return {u for u in sets if not any(v<u for v in sets)}


class Observations(unittest.TestCase):
    def test_keys_against_subsets(self):
        rng=random.Random(640)
        keys=list('abcde')
        for _ in range(80):
            table={str(i):[{k for k in space if rng.randrange(2)} for space in (keys,'xyz')]
                   for i in range(6)}
            q=frozenset(k for k in keys if rng.randrange(2))
            def value(bits):
                matches={k for k,(a,b) in table.items() if bits<=a}
                answers=[table[k][1] for k in matches]
                return (matches,set.intersection(*answers),set.union(*answers)) if answers else (set(),None,None)
            result=cue.compile_table(table,q,keys)
            hits,common,any_=value(q)
            self.assertEqual(sorted(hits),result['match'])
            def compare(k,rule):
                self.assertEqual({frozenset(g) for g,w in result[k]},
                                 minima([s for s in subsets(q) if rule(*value(s))]))
                for g,w in result[k]:
                    self.assertEqual(set(g),w.keys())
                    for col,row in w.items():
                        self.assertEqual(set(g)-table[row][0],{col})
            if hits:
                compare('identify',lambda a,b,c:a==hits)
                compare('retain',lambda a,b,c:b==common)
                compare('answers',lambda a,b,c:(b,c)==(common,any_))
            else:
                compare('conflict',lambda a,b,c:not a)
                self.assertEqual({frozenset(g) for g,w in result['restore']},
                                 minima([q-a for a,b in table.values()]))
        with self.assertRaises(ValueError):
            cue.compile_table({'r':[[],[]]},['u'])

    def test_all_pairs_can_agree(self):
        data=dict(keys=['x'],rows=[['u',[0],['a','b']],['v',[0],['b','c']],['w',[0],['a','c']]])
        self.assertEqual(options.solve(data),dict(rules=[],conflict=['u','v','w']))
        data['rows'][2][1]=[False]
        result=options.solve(data)
        self.assertEqual(options.lookup(result,{'x':0}),[[['x'],['b']]])
        self.assertEqual(options.lookup(result,{'x':False}),[[['x'],['a','c']]])
        self.assertEqual(options.lookup(result,{'x':True}),[[['x'],[]]])
        self.assertEqual(options.lookup(result,{}),[])
        self.assertEqual(len(options.solve(data,dict(allow=[]))['conflict']),3)
        self.assertEqual(options.solve(dict(keys=[],rows=[['a',[],['n']]]))['rules'][0]['read'],[])

    def test_nonunique_actions_by_brute_force(self):
        rng=random.Random(34)
        for _ in range(100):
            keys=list('abcde')
            rows=[[str(i),[rng.randrange(2) for k in keys],rng.sample(list('pqrs'),rng.randint(1,4))]
                  for i in range(9)]
            allowed=rng.sample(keys,rng.randrange(6))
            result=options.solve(dict(keys=keys,rows=rows),dict(allow=allowed))
            def good(cols,filter_ids=None):
                buckets={}
                for k,x,acts in rows:
                    if filter_ids is None or k in filter_ids:
                        at=tuple(x[keys.index(c)] for c in cols)
                        buckets.setdefault(at,set(acts)).intersection_update(acts)
                return all(buckets.values())
            expected=minima([s for s in subsets(allowed) if good(s)])
            self.assertEqual({frozenset(r['read']) for r in result['rules']},expected)
            if result['conflict']:
                bad=set(result['conflict'])
                self.assertFalse(good(allowed,bad))
                self.assertTrue(all(good(allowed,bad-{i}) for i in bad))
            for r in result['rules']:
                s=set(r['read'])
                for k,w in r['delete'].items():
                    self.assertFalse(good(s-{k},set(w)))
                for k,x,actions in rows:
                    parts=options.lookup({'rules':[r]},dict(zip(keys,x)))
                    self.assertTrue(parts[0][1] and set(parts[0][1])<=set(actions))

    def test_reject(self):
        data=dict(keys=['x'],rows=[['1',[0],['v']]])
        for t in (dict(data,keys=['x','x']),dict(data,rows=[]),dict(data,rows=data['rows']*2),
                  dict(data,rows=[['1',['1'],[]]]),dict(data,rows=[['1',[],['a']]])):
            with self.assertRaises(ValueError):
                options.solve(t)
        with self.assertRaises(ValueError):
            options.solve(data,dict(allow=['v']))


def sample(text='x'):
    def f(**kw):
        return dict(grade='数值',statement=text+' 邻接\t列\n行',scope='量\t域\\',relation='local',**kw)
    facts={'fact:a':f(sources=['il:1']),'fact:b':f(steps=[dict(kind='repair',**{'from':'fact:a'})]),
           'fact:c':f(steps=[dict(kind='derive',**{'from':'fact:a'})]),
           'fact:d':f(steps=[dict(kind='derive',**{'from':'fact:c'})]),
           'fact:off':f(sources=['tool:other'])}
    il={'il:1':dict(g='?',bet=8,claim='q'*80,kv={'settle':'a','other':'c'}),
        'il:2':dict(g='~',claim='r'*80,kv={'was':'1','outcome':'miss'}),
        'il:3':dict(g='x',claim='w'*80,kv={'via':'2'})}
    return briefing.Index(facts,il,{'tool:one':{},'tool:two':{},'tool:other':{}},
                          {'task:1':dict(uses=['tool:one','fact:a']),
                           'task:2':dict(uses=['tool:two','fact:b'])})


class Pages(unittest.TestCase):
    def test_unassigned(self):
        s=sample()
        self.assertEqual(s.anchors(['tool:other'])[1],(set(),{'fact:off'},set()))
        self.assertEqual(s.anchors(['tool:one','tool:two'])[1],(set(),set(),{'fact:a','fact:b'}))
        with self.assertRaises(ValueError):
            s.anchors(['missing'])
        for n in (0,1,-5):
            with self.assertRaises(ValueError):
                s.prepare(['tool:one'],n)
        self.assertEqual(len(s.prepare(['tool:one'])['body']),5)

    def test_union_prices(self):
        rng=random.Random(298)
        for _ in range(60):
            keys=list(range(8))
            groups={k:frozenset([k]+rng.sample(keys,rng.randrange(3))) for k in keys}
            prices={k:rng.randrange(1,20) for k in keys}
            weights={k:rng.randrange(1,10) for k in keys}
            cap=rng.randrange(50)
            def valuation(g):
                return sum(weights[k] for k in g),-sum(prices[k] for k in g)
            choices={frozenset().union(*(groups[k] for k in s)) for s in subsets(keys)}
            val=max(valuation(g) for g in choices if -valuation(g)[1]<=cap)
            got=briefing.choose(groups,prices,weights,cap)
            self.assertIn(got,choices)
            self.assertEqual(val,valuation(got))

    def test_page_chain(self):
        index=sample()
        book=pages.Book(index,['tool:one'])
        nxt=pages.Book(index,['tool:one'],adjacent=True)
        seen=set()
        prev=None
        while len(seen)<len(book.rows):
            n=book.minimum(seen)
            with self.assertRaisesRegex(ValueError,str(n)):
                book.page(n-1,prev)
            text=book.page(n,prev)
            self.assertLessEqual(len(text.encode()),n)
            info=pages.unpack(text)
            ids={t[0] for t in info['body']}
            self.assertTrue(ids and not ids&seen)
            self.assertEqual('il:1' in ids,'il:2' in ids)
            self.assertTrue(set(info['previous'])<=seen)
            seen.update(ids)
            self.assertEqual(seen,briefing.closure(seen,index.links))
            if info['remaining']:
                with self.assertRaisesRegex(ValueError,'finish'):
                    nxt.page(after=text)
            prev=text
        self.assertEqual(seen,book.rows.keys())
        self.assertFalse(pages.unpack(prev)['remaining'])
        after=nxt.page(after=prev)
        self.assertEqual([r[0] for r in pages.unpack(after)['body']],['fact:c'])
        self.assertNotIn('fact:d',nxt.rows)
        with self.assertRaisesRegex(ValueError,'finish'):
            nxt.page()

    def test_reject_stale_rows(self):
        b=pages.Book(sample(),['tool:one'])
        doc=b.page()
        with self.assertRaisesRegex(ValueError,'stale'):
            pages.Book(sample('diff'),['tool:one']).page(after=doc)
        with self.assertRaisesRegex(ValueError,'incompatible'):
            b.page(after=doc.replace('qqqq','qqxy'))
        for bad in (doc[:-1],doc+doc.splitlines(True)[1],doc.replace('!B1','!B2'),
                    ''.join(s for s in doc.splitlines(True) if 'www' not in s)):
            with self.assertRaises(ValueError):
                pages.unpack(bad)

    def test_real_examples(self):
        with closing(atlas.connect()) as db:
            def run(k):
                return terms.evaluate(db,'term:'+k)['value']
            self.assertEqual(run('recover-task')['match'],['task:interrupt'])
            self.assertEqual(run('reader-keys')['conflict'],['fact:X27-target.hold','fact:M63-cost.old'])
            self.assertEqual(len(run('collision-keys')['conflict']),2)
            self.assertEqual(run('low-priority')[0][1][0],'23156')
            self.assertEqual(run('other-priority')[0][1][0],'12356')
            self.assertEqual(len(run('key15869')['rules'][0]['read']),2)
            self.assertEqual(len(run('key16381')['rules'][0]['read']),5)
            self.assertEqual(run('query'),dict(ask=1220297,paid=0))
            book=pages.Book(briefing.live(db),['term:query'])
            self.assertIn('fact:X36-priority.replay',book.rows)


if __name__=='__main__':
    unittest.main()
