"""Adversarial and independent checks for the research language and experiments."""
import ast
from contextlib import ExitStack,closing
from collections import Counter
import importlib.util
from itertools import combinations,combinations_with_replacement,permutations,product
import json
from pathlib import Path
from random import Random
import sqlite3
import tempfile
import unittest

import atlas
import attention
import basis
import circuit
import corpus
import delta
import dilate
import experience
import future
import inquire
import memory
import pack
import pulse
import spectrum
import terms
import think


NUMPY=importlib.util.find_spec('numpy') is not None
EXP=atlas.ROOT/'experiments/X34'


def saved(name):
    return json.loads((EXP/(name+'.json')).read_text())


def subsets(a):
    return [frozenset(s) for n in range(len(a)+1) for s in combinations(a,n)]


def row(k,op='literal',args=(),p=None,domain='D',evidence=()):
    return ['term:'+k,op,list(args),domain,p,None,list(evidence)]


def minor(rows):
    if not rows:
        return 1
    return sum((-1)**i*a*minor([r[:i]+r[i+1:] for r in rows[1:]]) for i,a in enumerate(rows[0]))


class Intervals(unittest.TestCase):
    def test_blocker(self):
        self.assertEqual(delta.blocker([]),[frozenset()])
        self.assertEqual(delta.blocker([[]]),[])
        cases=subsets(range(3))
        for edges in subsets(cases):
            m=[s for s in cases if all(s&e for e in edges)]
            self.assertEqual(set(delta.blocker(edges)),{s for s in m if not any(v<s for v in m)})
        with self.assertRaises(ValueError):
            delta.blocker([[1,2]],limit=1)

    def test_all_prime_boxes(self):
        r=Random(34)
        atoms=list(range(4))
        cases=subsets(atoms)
        for _ in range(52):
            p,n=(r.sample(cases,r.randrange(8)) for t in range(2))
            yes={s for s in cases if any(e<=s for e in p) and not any(e<=s for e in n)}
            cubes=[(a,b) for a in cases for b in cases if not a&b and
                   all(s in yes for s in cases if a<=s and not b&s)]
            minimal={(a,b) for a,b in cubes if not any((u<a and v<=b) or (u<=a and v<b) for u,v in cubes)}
            found=delta.difference(p,n)
            self.assertEqual({(frozenset(x['on']),frozenset(x['off'])) for x in found},minimal)
            for s in cases:
                self.assertEqual(any(delta.accepts(t,s) for t in found),s in yes)
                for t in found:
                    on,off=map(set,delta.missing(t,s))
                    self.assertTrue(delta.accepts(t,(s|on)-off))

    def test_effects_and_learning(self):
        boxes=delta.difference([[1],[2]],[[1,4],[2,3]])
        rows=delta.effects(boxes,subsets(range(5)))
        self.assertTrue(delta.distinguish(rows)['tests'])
        self.assertEqual(delta.distinguish([[0],[0]])['same'],[[0,1]])
        self.assertEqual(delta.separate([1],[('same',[1])])['collision'],'same')
        data=saved('change')
        self.assertEqual(delta.learn(data['train']['old'],[0,1])['collision'],[0,1])
        fit=delta.learn(data['train']['rows'],[0,1])
        self.assertEqual(fit['rules'][0]['read'],[10])
        for trial in data['test']['cases']:
            self.assertEqual(delta.predict(fit,[trial['features']]),[[[trial['answer']]]])
        self.assertEqual(delta.predict(delta.learn([[0],[1]],[1,0]),[[2]]),[[[]]])

    def test_synthesis(self):
        for d,size in enumerate([0,0,2,400],1):
            cols=dilate.binary(d)
            obs=dilate.compile_changes(cols,2,2)
            self.assertEqual(len(obs['intervals']),size)
            if size<50:
                self.assertTrue(all(dilate.check_interval(cols,obs,t) for t in obs['intervals']))
        # The algorithm accepts repeated physical addresses with equal observed letters.
        self.assertEqual(dilate.histogram([[1],[1]],2)[(2,)][frozenset([0,1])],[0,1])
        with self.assertRaises(ValueError):
            dilate.histogram([[1]]*100,40)

    def test_arbitrary_integer_columns(self):
        rows=[[-2],[0],[1],[2],[5]]
        for q in (2,3):
            rules=dilate.compile_changes(rows,2,q)['intervals']
            for s in subsets(range(len(rows))):
                def allowed(scale):
                    return {v//scale for t in combinations_with_replacement(sorted(s),2*scale)
                            if max(Counter(t).values())<=scale
                            for v in [sum(rows[i][0] for i in t)] if v%scale==0}
                self.assertEqual({r['report'][0] for r in rules if delta.accepts(r,s)},allowed(q)-allowed(1))

    def test_minors_and_half_steps(self):
        for d in (1,2,3):
            cols=[[1,*w] for w in dilate.binary(d)]
            large=set()
            without_total=set()
            for r in range(1,d+2):
                for sites in combinations(range(len(cols)),r):
                    minors=[]
                    for axes in combinations(range(d+1),r):
                        v=abs(minor([[cols[i][j] for j in axes] for i in sites]))
                        self.assertLessEqual(v,2)
                        minors.append(v)
                        if v>1 and 0 not in axes:
                            without_total.add(sites)
                    # A vertex on these free columns needs only one unimodular
                    # row selection. A large minor alone does not obstruct it.
                    if max(minors)>0 and 1 not in minors:
                        self.assertEqual((d,r,max(minors)),(3,4,2))
                        large.add(sites)
            if d==3:
                self.assertEqual(without_total,{(3,5,6)})
                self.assertEqual(large,{(0,3,5,6),(1,2,4,7)})
                for s in large:
                    for v in set(range(8))-set(s):
                        # Twice each outside column is a signed sum of all four.
                        self.assertTrue(any(all(2*cols[v][j]==sum(a*cols[i][j] for a,i in zip(sign,s))
                                                for j in range(4)) for sign in product((-1,1),repeat=4)))


class Language(unittest.TestCase):
    def test_untrusted(self):
        for t in [[],row('a','exec'),row('a','take'),row('a','reject'),row('../bad'),
                  row('bad',p=float('inf')),row('a',evidence=['q','q']),row('a',domain=None)]:
            with self.assertRaises(ValueError):
                terms.validate(t)
        with self.assertRaises(ValueError):
            terms.evaluate(None,'term:a',[row('a','join',['term:b']),row('b','join',['term:a'])])
        with self.assertRaises(ValueError):
            terms.evaluate(None,'term:a',[row('a'),row('a')])
        with self.assertRaises(ValueError):
            terms.evaluate(None,'term:a',[row('a',evidence=['missing'])])
        for f in ('/etc/passwd','../data.json','experiments/X34/../test.json','experiments/X34/test.json'):
            with self.assertRaises(ValueError):
                terms.artifact(dict(file=f,sha256='0'*64))

    def test_trace(self):
        seq=[row('r',p={'items':[8]}),row('x','take',['term:r'],['items',0]),
             row('q','join',['term:x','term:x'])]
        result=terms.evaluate(None,'term:q',seq)
        self.assertEqual(result['value'],[8,8])
        self.assertEqual(len(result['trace']),3)
        self.assertEqual(result,terms.evaluate(None,'term:q',seq[::-1]))
        seq[0][5]='changed rival'
        self.assertNotEqual(result['sha256'],terms.evaluate(None,'term:q',seq)['sha256'])

    def test_prediction_guard(self):
        seq=[row('x',p=[[1],[2]]),row('y',p=[2,3]),row('fit','learn',['term:x','term:y']),
             row('out','predict',['term:fit','term:x'],domain='different')]
        with self.assertRaises(ValueError):
            terms.evaluate(None,'term:out',seq)
        seq[-1][1]='challenge'
        self.assertEqual(terms.evaluate(None,'term:out',seq)['value']['trained'],'D')

    def test_inverse(self):
        words=[[0,0,0],[1,1,0],[1,0,1],[0,1,1]]
        v=basis.dual(words)
        self.assertEqual(v['den'],2)
        for a,row in enumerate(v['matrix']):
            for b,w in enumerate(words):
                self.assertEqual(row[0]+sum(x*y for x,y in zip(row[1:],w)),2*int(a==b))
        for p in permutations(range(3)):
            for f in product([0,1],repeat=3):
                target=basis.substitute(v['matrix'],list(p),list(f))[::-1]
                m=basis.match(target,v['matrix'])
                out=basis.substitute(v['matrix'],m['perm'],m['flip'])
                self.assertEqual([out[i] for i in m['rows']],target)
        with self.assertRaises(ValueError):
            basis.dual([[1],[1]])

    def test_inert_ast(self):
        source="X=[[-1,0],[0,1]]\nY=[[exit(4),3],[0,1]]\ndef x():pass\ndef x():pass\nZ=np.array([[1,2],[3,4]])\n"
        tree=ast.parse(source)
        self.assertEqual([s['name'] for s in basis.literals(tree)],['X','Z'])
        self.assertEqual([s['symbol'] for s in corpus.functions(tree)],['x','x@4'])

    def test_future(self):
        x={'a':[0,{'open':[0,'c'],'other':[2,'a']}],
           'b':[0,{'open':[0,'d'],'other':[2,'b']}],
           'c':[0,{'more':[1,'c']}],'d':[0,{'more':[2,'d']}],'e':[1,{}]}
        cases=dict(states=x,pairs=[['a','b'],['a','c'],['a','e']])
        r=future.quotient(cases)
        self.assertEqual([t['kind'] for t in r['tests']],['price','enabled','read'])
        self.assertEqual(r['tests'][0]['path'],['open','more'])
        self.assertIsNone(future.quotient(cases,['open','other'])['tests'][0])
        self.assertEqual(len(future.quotient(r)['states']),len(r['states']))
        with self.assertRaises(ValueError):
            future.quotient(cases,['wrong'])

    def test_shortest(self):
        # A transition price at depth two must not mask a one-step output difference.
        v={'a':[0,{'x':[1,'c'],'y':[1,'a']}],'b':[0,{'x':[1,'d'],'y':[1,'e']}],
           'c':[0,{}],'d':[0,{'z':[1,'a']}],'e':[1,{}]}
        w=future.quotient(dict(states=v,pairs=[['a','b']]))
        self.assertEqual(w['tests'][0]['path'],['y'])


class Spectra(unittest.TestCase):
    def test_generator_formula(self):
        for d in range(2,9):
            for small in subsets(range(1,d-1)):
                g=sorted(small|{d-1})
                m=spectrum.create(g)
                possible={0}
                for q in range(1,19):
                    if any(q-a in possible for a in g):
                        possible.add(q)
                    w=spectrum.witness(m,q)
                    self.assertEqual(w is not None,q in possible)
                    if w:
                        self.assertTrue(spectrum.valid(m,q,w))
        for invalid in [[],[-1],[False],[1.1],[512]]:
            with self.assertRaises(ValueError):
                spectrum.create(invalid)

    def test_twins(self):
        for m in range(3,20):
            r=spectrum.twins(m)
            self.assertEqual(r['star']['peak'],m-1)
            self.assertEqual(r['cycle']['peak'],1)
            for k in ['star','cycle']:
                s=r[k]
                self.assertEqual(len(s['words']),2*m+2)
                self.assertEqual(len(set(s['words'])),2*m+2)
                self.assertTrue(all(a in s['words'] and b in s['words'] for a,b in s['drop']))
                self.assertFalse(any(a^b==(1<<s['d'])-1 for a,b in combinations(s['words'],2)))
                if m<=4:
                    for q in [1,m-1,m]:
                        exact=[p for p in combinations_with_replacement(s['words'],2*q)
                               if spectrum.valid(s,q,list(Counter(p).items()))]
                        self.assertEqual(bool(exact),q>1)
                        if q==m:
                            self.assertEqual(len(exact),1)
                            self.assertEqual(Counter(exact[0]),Counter(dict(s['critical'])))

    def test_all_maps(self):
        s=spectrum.create([3,4])
        c,z=spectrum.six(s['words']*2)
        images=set()
        for p in permutations(c):
            tab=spectrum.affine(p,z)
            self.assertEqual({tab[v] for v in s['words']},set(s['words']))
            images.add(tab.index(31^tab[0]))
        self.assertEqual(len(images),10)
        for dx in range(32):
            self.assertEqual(bool(spectrum.align(c,z,dx)),dx in images)
        a,b=spectrum.twins(3)['star'],spectrum.twins(3)['cycle']
        p=spectrum.split8(a['words'])
        to=spectrum.arrange(spectrum.split8(b['words']),31)
        count=0
        for dx in range(32):
            src=spectrum.arrange(p,dx)
            if src:
                tab=spectrum.transport(src,to)
                self.assertEqual(tab[0]^tab[dx],31)
                self.assertEqual({tab[v] for v in a['words']},set(b['words']))
                count+=1
        self.assertEqual(count,9)
        with self.assertRaises(ValueError):
            spectrum.transport([0,0],[1,2])

    def test_audit_threshold(self):
        t=saved('twins-check')
        for name,expected in [('real',139),('rotation',108)]:
            rows=t['checks'][name]
            self.assertTrue(all(b==0 and a in (1,2,None) for n,i,dx,a,b in rows))
            self.assertEqual(sum(a is not None for n,i,dx,a,b in rows),expected)
        first=saved('verified')['lift']['examples']['real']
        self.assertEqual(first['actual'],[[7411,123791]])
        self.assertEqual(sum(first['actual'][0]),first['n'])


class Questions(unittest.TestCase):
    def test_irreducible(self):
        q=inquire.Questions([[0],[0]])
        self.assertEqual(q.compile([0,1]),dict(collision=[0,1]))
        self.assertEqual(q.compile([0,1],[0,1])['tree'],{'out':1})
        with self.assertRaises(ValueError):
            q.compile([0,1],[1,-1])
        with self.assertRaises(ValueError):
            inquire.run(inquire.solve(dict(rows=[[1],[2]],labels=[0,1]))['tree'],lambda j:7)

    def test_exact_uniform(self):
        rows=inquire.binary(5)
        for specific,expected in [(False,74),(True,86)]:
            y=[(i if specific else 1) if (i&3 and i&12 and i&16) else 0 for i in range(32)]
            r=inquire.solve(dict(rows=rows,labels=y))
            self.assertEqual((r['worst'],r['loss'],r['mass'],r['subproblems']),(5,expected,32,2451))
            self.assertEqual(r['tree']['ask'],15)
            self.assertEqual(len(inquire.fixed_parity(5,y,[1]*32)),5)

    def test_fixed_vs_all(self):
        rows=inquire.binary(3)
        for mask in range(256):
            y=[mask>>j&1 for j in range(8)]
            basis=inquire.fixed_parity(3,y,[1]*8)
            for n in range(len(basis)+1):
                valid=any(all(y[a]==y[b] or any(rows[a][h]!=rows[b][h] for h in cols)
                              for a,b in combinations(range(8),2)) for cols in combinations(range(7),n))
                self.assertEqual(valid,n==len(basis))

    def test_general_prices(self):
        rows=[[1,'a'],[1,'b'],[2,'c'],[2,'a']]
        y=['x','x','z','w']
        w=[4,1,2,3]
        out=inquire.solve(dict(rows=rows,labels=y,weights=w,prices=[3,4]))
        self.assertEqual((out['loss'],out['worst']),(50,7))
        for x,label in zip(rows,y):
            self.assertEqual(inquire.run(out['tree'],x.__getitem__)[0],label)

    @unittest.skipUnless(NUMPY,'NumPy optional')
    def test_compiling_the_solver(self):
        r=Random(340)
        for rows in [inquire.binary(4),[[0,0,0],[1,1,0],[1,0,1],[1,1,1]]]:
            requests=[dict(labels=[r.randrange(4) for _ in rows],
                           weights=[1]+[r.randrange(4) for _ in rows[1:]]) for i in range(32)]
            result=circuit.solve(dict(rows=rows,instances=requests))
            for s,t in zip(requests,result):
                old=inquire.solve(dict(s,rows=rows))
                del old['subproblems']
                self.assertEqual(t,old)

    def test_shift_and_prices(self):
        d=saved('ask')
        for arm in ('real','rotation'):
            rows=d[arm]['scans']
            t=d[arm]['total']
            costs=Counter()
            for row0 in rows:
                costs.update(row0['stats'])
            self.assertEqual(dict(costs),t)
            self.assertEqual(t['fixed_points'],0)
            self.assertLess(t['map.physical'],t['map.fixed'])
            self.assertLessEqual(t['flag.optimal.loss'],t['flag.ambient.loss'])
        self.assertEqual(saved('reuse')['sha256'],saved('benchmark')['sha256'])


class Corpus(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.graph=atlas.connect()
        cls.db=corpus.connect(cls.graph)

    @classmethod
    def tearDownClass(cls):
        cls.graph.close()
        cls.db.close()

    def test_manifest(self):
        raw='abc四丁\nabcde六七八九十'.encode()
        cuts=list(corpus.parts(raw,6))
        self.assertEqual(''.join(raw[a:b].decode() for a,b in cuts),raw.decode())
        self.assertTrue(corpus.audit(self.db,self.graph)['ok'])

    def test_incremental(self):
        with ExitStack() as stack:
            def database():
                return stack.enter_context(closing(sqlite3.connect(':memory:')))
            root=Path(stack.enter_context(tempfile.TemporaryDirectory())).resolve()
            graph=database()
            graph.executescript("""
                create table node(id,kind,title,body,path);
                create table edge(a,rel,b);
                insert into node values('a','note','alpha','alpha','source.py');
                insert into node values('b','note','beta','beta','gone.py');
                insert into edge values('b','uses','a');
            """)
            def files():
                return [(p.name,corpus.sha(p.read_bytes()),p.stat().st_size,'text')
                        for p in sorted(root.iterdir())]
            (root/'source.py').write_text('def alpha(): return 1\n')
            (root/'same.py').write_text('def unchanged(): pass\n')
            (root/'gone.py').write_text('Y=[[8,9],[6,7]]\n')
            before=database()
            corpus.build(before,graph,root,files(),'old')
            (root/'source.py').write_text('def changed(): return 22\n')
            (root/'gone.py').rename(root/'other.py')
            (root/'new.md').write_text('新的变化\n'*2400)
            graph.executescript("""
                delete from node where id='b';
                delete from edge;
                update node set title='edited',body='edited' where id='a';
                insert into node values('c','note','new','new','new.md');
                insert into edge values('a','uses','c');
            """)
            cold,warm=database(),database()
            corpus.build(cold,graph,root,files(),'new')
            corpus.build(warm,graph,root,files(),'new',before)
            for tab in ('unit','link','files','spans','idx','meta','compiled'):
                def all_rows(db):
                    return sorted(db.execute('select * from '+tab))
                self.assertEqual(all_rows(cold),all_rows(warm),tab)
            self.assertFalse(warm.execute("select 1 from idx where idx match 'alpha'").fetchone())

    def test_exact_views(self):
        for k in ('fact:X34-action.compile','tool:X34-circuit','term:menu','il:2fd322',
                  'paper:X34-Most','proc:X30-join','rev:R0','rule:0'):
            self.assertEqual(terms.load(self.graph,k),corpus.get(self.db,k))
            self.assertTrue(think.materialize(self.db,self.graph,k,True)['raw'])
        t=think.materialize(self.db,self.graph,'fn:x/kg/terms.py#evaluate',True)
        self.assertIn('def evaluate',t['raw'])
        text=[]
        k='file:x/kg/terms.py'
        while k:
            page=think.materialize(self.db,self.graph,k,True)
            text.append(page['raw'])
            k=page['next']
        self.assertEqual(''.join(text),(atlas.HOME/'terms.py').read_text())

    def test_recover_previous_sources(self):
        v=basis.search(self.db,{'words':[[1,0],[0,1],[0,0]]})
        self.assertTrue({'TO_CELLS','UVD','J'}<={x['name'] for x in v['candidates']})
        self.assertTrue({'fact:X31-unify.ternary','fact:M67-zero.invert'}<={x['id'] for x in v['records']})
        f=terms.load(self.graph,'fact:X31-unify.ternary')[4][1]
        v=basis.search(self.db,{'form':f})
        self.assertTrue(v['same'])
        self.assertTrue(v['operators'][0]['matches']['candidates'])

    def test_packs(self):
        for tier,n in [('front',32000),('core',256000),('atlas',600000),('all',1800000)]:
            body=pack.render(self.db,n,tier)
            self.assertLessEqual(len(body.encode()),n)
            header,rows=pack.parse(body)
            for k in ('tool:X34-memory','task:action-equivalence','term:menu'):
                self.assertIn(k,rows)
            self.assertEqual(header['tier'],tier)
        with self.assertRaises(ValueError):
            pack.render(self.db,512)
        with self.assertRaises(ValueError):
            pack.parse(body[:-1])
        s=pack.decisions(self.db,self.graph,640000)
        h,r=pack.read_decisions(s)
        self.assertIn('by',r['il:e7fe7a'][-1])
        self.assertIn('D=2',r['fact:X34-scale.monoid'][3])
        self.assertEqual(r['term:menu'],terms.load(self.graph,'term:menu')[1:])

    def test_shadowing_and_actions(self):
        with self.assertRaises(ValueError):
            terms.evaluate(self.graph,'term:root',[row('root')])
        self.assertEqual(terms.evaluate(self.graph,'term:collision')['value']['collision'],[0,1])
        self.assertIsNone(terms.evaluate(self.graph,'term:coarse')['value']['tests'][0])
        self.assertEqual(terms.evaluate(self.graph,'term:refine')['value']['tests'][0]['path'],['q=3','once'])
        for role in ('lead',*pulse.ROLES):
            view=pulse.frame(self.graph,'action-equivalence',role)
            pulse.verify(view)
            for k in ('term:refine','term:policies'):
                self.assertIn(k,view['cards'])
        self.assertIn('think run term:refine',memory.state(self.graph,'term:refine')['cards']['term:refine']['replay'])

    def test_search(self):
        search=attention.Search(self.db)
        for limit in (512,1300,4096,6000):
            q=search.focus('fact:X34-scale.twins',limit)
            self.assertLessEqual(len(terms.code(q).encode()),limit)
        self.assertIn('fact:X34-scale.twins',[c[1][0] for c in q['cards']])
        self.assertEqual(q['missing'],[])
        earlier=['a','b','a']
        v=experience.split({'session':['a','b','c']},['b','d'],['d','b'],earlier)
        self.assertEqual(v['revisit'],['a','b'])
        self.assertEqual(set(v['fresh']),{'c','d'})
        self.assertFalse(any(t in experience.clean('X34 il:adb843 term:twins a query')
                            for t in ('adb843','X34','twins')))

    def test_replay_inputs(self):
        d=saved('reading')
        self.assertEqual(d['total']['fresh']['n'],69)
        self.assertTrue(all(not(set(v['five']['unseen'])&set(v['five']['handles']))
                            for t in d['trials'] for v in t['rows']))
        self.assertEqual(sum(1 for k in saved('history')['source']['hits']),3)

    def test_draft_to_action(self):
        import idea
        q='同样的物理位置能否在放大以后重复使用'
        alias='fact:M67-packing.sites'
        session=idea.compose(self.graph,self.db,q,aliases=[alias],budget=8192)
        self.assertLessEqual(len(terms.code(session).encode())+1,8192)
        self.assertEqual(session['prior'][1][0],'id')
        old=pulse.recall(q,None,5,[],5,self.graph)
        self.assertEqual(session['recall'],[r['id'] for r in old['hits']])
        self.assertEqual(session['reserve'],old['reserve'])
        self.assertIn(alias,[row[0] for row in session['body']])
        self.assertIn('term:refine',[row[0] for row in session['run']])
        for k,op,via in session['run']:
            self.assertEqual(op,terms.load(self.graph,k)[1])
        result=terms.evaluate(self.graph,'term:refine')['value']
        self.assertEqual([t['values'] for t in result['tests']],[[1,0],[2,0],[None,0]])

    def test_draft_to_correction(self):
        import idea
        import reading
        import think
        q='one sided report basis for three ternary words'
        like=think.match(self.graph,self.db,'term:inverse')
        r=idea.compose(self.graph,self.db,q,read=['il:652a76'],shape=like,budget=8192)
        self.assertEqual(len(r['change'])+r['missing']['change'],len(list(idea.structural(like))))
        self.assertIn(['il:652a76','settles','il:8eae04'],r['links'])
        self.assertLessEqual(len(terms.code(r).encode())+1,8192)
        keys=[v[0] for v in r['body']]
        self.assertNotIn('il:652a76',keys)
        self.assertIn('il:8eae04',keys)
        self.assertEqual(len(keys),len(set(keys)))
        links=reading.exclusions(self.graph)
        for t in r['body']:
            self.assertEqual(t,corpus.get(self.db,t[0]))
            for link in reading.related(links,[t[0]]):
                self.assertIn(link,r['links'])


if __name__=='__main__':
    unittest.main()
