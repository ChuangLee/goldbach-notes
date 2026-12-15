"""Counterexamples plus small exhaustive checks with no matrix dependency."""
from itertools import product,combinations
from random import Random
from fractions import Fraction
from collections import defaultdict
import json
import unittest

import ability
import blind
import repair
import quotient
import withdraw
import horizon
import terms
import think

def subsets(xs):
    return [list(t) for i in range(len(xs)+1) for t in combinations(xs,i)]


def partitions(n):
    if not n:
        yield ()
    else:
        for p in partitions(n-1):
            for t in range(max(p,default=-1)+2):
                yield p+(t,)


def price(spec,task):
    # Independent feasibility search for one task, without a partition DP.
    n=len(task)
    initial=spec.get('start','@')
    def pick(v,i):
        return v[i] if isinstance(v,list) else v
    def solve(state,budget):
        if len({task[i] for i,m in state})==1:
            return 0
        answers=[]
        for op in sorted({r[1] for r in spec['actions']}):
            pools=defaultdict(list)
            for i,m in state:
                rows=[r for r in spec['actions'] if r[0]==m and r[1]==op]
                if not rows or rows[0][2]>budget:
                    break
                _,_,cost,signals,go=rows[0]
                pools[signals[i]].append((i,pick(go,i)))
            else:
                answers.append(cost+max(solve(v,budget-cost) for v in pools.values()))
        return min(answers,default=1000)
    groups=defaultdict(list)
    for i,x in enumerate(spec.get('given',[None]*n)):
        groups[x].append((i,pick(initial,i)))
    return max(solve(s,spec['budget']) for s in groups.values())


def game(r,n):
    actions=[]
    for k in ('@','b'):
        for op,c in [('x',1),('y',1),('z',2)]:
            if op!='x' and r.randrange(3)==0:
                continue
            actions.append([k,op,c,[r.randrange(2) for i in range(n)],
                            [r.choice(['@','b',None]) for i in range(n)]])
    return dict(worlds=list('abcdef'[:n]),budget=r.randrange(4),
                given=[r.randrange(2) for i in range(n)],actions=actions)


def rank(rows):
    if not rows:
        return 0
    a=[[Fraction(x) for x in row] for row in rows]
    lo=0
    for col in range(len(a[0])):
        pivot=next((j for j in range(lo,len(a)) if a[j][col]),None)
        if pivot is None:
            continue
        a[pivot],a[lo]=a[lo],a[pivot]
        for j in range(lo+1,len(a)):
            c=a[j][col]/a[lo][col]
            a[j]=[x-c*y for x,y in zip(a[j],a[lo])]
        lo+=1
    return lo


class Plans(unittest.TestCase):
    def test_generated_interviews(self):
        r=Random(518)
        for _ in range(38):
            n=r.randint(2,6)
            methods=[ability.reach(game(r,n)) for _ in range(r.randint(2,5))]
            candidates=ability.coalitions(methods)
            truth={}
            for t in partitions(n):
                pattern=tuple(ability.score(m,list(t))['possible'] for m in methods)
                if any(pattern) and not all(pattern):
                    truth[pattern]=min(truth.get(pattern,n+1),len(set(t)))
            self.assertEqual({k:len(set(t)) for k,t in candidates.items()},truth)
            for key,t in candidates.items():
                self.assertEqual(key,tuple(ability.score(m,list(t))['possible'] for m in methods))

    def test_all_decisions(self):
        r=Random(511)
        for trial in range(30):
            n=r.randint(2,5)
            pair=[game(r,n),game(r,n)]
            reports=[ability.reach(m) for m in pair]
            for limit in range(1+min(t['budget'] for t in pair)):
                different=ability.contrast(*reports,{'cap':limit})
                hist=[[0]*n for _ in range(4)]
                for t in partitions(n):
                    depth=[price(m,t) for m in pair]
                    for cost,result in zip(depth,reports):
                        check=ability.score(result,list(t))
                        self.assertEqual(check['possible'],cost<1000)
                        if check['possible']:
                            self.assertEqual(cost,check['cost'])
                    a,b=[d<=limit for d in depth]
                    for i,ok in enumerate([a,b,b and not a,a and not b]):
                        hist[i][max(t)]+=int(ok)
                self.assertEqual(hist,[different[k] for k in ('old','new','gain','lost')])
                w=different['test']
                if any(hist[2]):
                    self.assertEqual(w['classes'],1+next(i for i,v in enumerate(hist[2]) if v))
                    self.assertGreater(price(pair[0],w['labels']),limit)
                    self.assertLessEqual(price(pair[1],w['labels']),limit)
                    self.assertGreaterEqual(different['width'][0],len(w['merge']))
                else:
                    self.assertIsNone(w)

    def test_bound_tight(self):
        for n in range(2,9):
            old=dict(worlds=list('abcdefhi'[:n]),budget=1,actions=[
                ['@',str((i,j)),1,[i if v==j else v for v in range(n)],None]
                for i,j in combinations(range(n),2)])
            new=dict(old,given=list(range(n)))
            report=blind.run(dict(old=old,new=new))
            self.assertEqual(report['gain'],[0]*(n-1)+[1])
            self.assertEqual(report['width'][0],n*(n-1)//2)
            self.assertEqual(report['test']['classes'],n)
            self.assertEqual(len(report['test']['merge']),n*(n-1)//2)

    def test_no_mode_leak_and_replay(self):
        spec=dict(worlds=['a','b'],start=['@','s'],budget=3,actions=[
            ['@','left',1,[0,1],None],['s','right',1,[0,1],None]])
        self.assertFalse(ability.score(ability.reach(spec),[1,2])['possible'])
        opts=spec['actions']+[['@','open',2,[0,0],'s'],['s','open',2,[0,0],'s']]
        m=ability.Experiment(dict(spec,actions=opts))
        r=m.compile()
        self.assertEqual(ability.score(r,[1,2])['cost'],3)
        t=json.loads(json.dumps(r['plans'][-1]['tree']))
        t[1][0][1][1][0][0]=1
        with self.assertRaises(ValueError):
            m.trace(t)
        for mod in [dict(start='absent'),dict(budget=True),dict(actions=[['@','x',0,[1,0],None]]),
                    dict(worlds=['a','a']),dict(given=[0])]:
            with self.assertRaises(ValueError):
                ability.reach(spec|mod)
        with self.assertRaises(ValueError):
            ability.frontier(r,4)
        with self.assertRaises(ValueError):
            blind.run(dict(op='call',args=['tool:X51-actions']))

    def test_repair(self):
        r=Random(512)
        for _ in range(80):
            n=r.randrange(2,6)
            system=game(r,n)
            tests=[[str(i),[r.randrange(2) for _ in range(n)],r.randrange(8)]
                   for i in range(r.randrange(6))]
            task=[r.randrange(3) for _ in range(n)]
            def works(rows):
                given=[(system['given'][i],*(t[1][i] for t in rows)) for i in range(n)]
                return price(dict(system,given=given),task)<1000
            opts=[(len(v),sum(t[2] for t in v)) for v in subsets(tests) if works(v)]
            report=repair.search(system,task,tests)
            self.assertEqual(bool(opts),report['possible'])
            if not opts:
                self.assertTrue(all(len({t[1][system['worlds'].index(i)]
                                  for i in report['unsplit']})==1 for t in tests))
                continue
            self.assertEqual(min(opts),(report['calls'],report['load']))
            for i in range(n):
                packet=[[system['given'][i],{k:report['codebook'][k][i] for k in report['query']}]]
                state=system.get('start','@')
                while True:
                    action=repair.respond(report,packet)
                    if 'ask' not in action:
                        break
                    x=next(t for t in system['actions'] if t[:2]==[state,action['ask']])
                    packet.append(x[3][i])
                    state=x[4][i] if isinstance(x[4],list) else x[4]
                self.assertEqual(task[i],action['answer'])
                self.assertLessEqual(action['spent'],system['budget'])
            with self.assertRaises(ValueError):
                repair.respond(report,packet+[None])

    def test_losing_four(self):
        # Each proper subset admits an old procedure; all four jointly fail.
        n=4
        game0=dict(worlds=list('abcd'),budget=1,actions=[
            ['@',str(i),1,[int(t<=i) if t in (i,i+1) else t+4 for t in range(n)],None]
            for i in range(n-1)])
        for i,row in enumerate(game0['actions']):
            row[3][i]=row[3][i+1]
        report=repair.search(game0,list(range(n)),[['same',[0]*n,0]])
        self.assertEqual(report['unsplit'],list('abcd'))
        z=repair.search(game0,list(range(n)),[['bit',[1,1,0,0],1]])
        self.assertTrue(z['possible'])
        with self.assertRaises(ValueError):
            repair.respond(z,[[None,{'bit':2}]])
        with self.assertRaises(ValueError):
            repair.respond(z,[[None,{}]])

    def test_same_algebra(self):
        r=Random(513)
        for d in range(1,6):
            portals=list('abcde'[:d])
            raw=[[r.randrange(3) for _ in range(1<<d)] for _ in range(4)]
            rows=[[[w,[(j>>b)&1 for b in range(d)]] for j,w in enumerate(t)] for t in raw]
            self.assertEqual(repair.words(dict(ports=portals,tables=raw)),
                repair.stars(dict(ports=portals,rows=rows,max=d)))
        with self.assertRaises(ValueError):
            repair.stars(dict(ports=['g'],rows=[[[2,[-1]]]],max=1))


class Additive(unittest.TestCase):
    def test_all_supports(self):
        r=Random(514)
        for _ in range(28):
            n=r.randint(2,7)
            ids=[str(i) for i in range(n)]
            a,b=r.randrange(4),r.randrange(4)
            costs=[r.randrange(6) for i in ids]
            W=[[r.randint(-1,1) for j in range(a+b)] for i in ids]
            def seen(I):
                v=[W[int(i)] for i in I]
                return rank(v)-rank([t[:a] for t in v])
            def score(I):
                return sum(costs[int(i)] for i in I),len(I)
            cols=['w'+str(j) for j in range(b)]
            data=dict(columns=cols,rows=[
                [i,costs[int(i)],{str(k):v for k,v in enumerate(t[:a])},t[a:]]
                for i,t in zip(ids,W)])
            full=seen(ids)
            eligible=[]
            for s in subsets(ids):
                check=quotient.observe(data,s)
                self.assertEqual(check['rank'],full)
                self.assertEqual(check['visible'],seen(s))
                self.assertEqual(check['complete'],check['visible']==full)
                audit=quotient.guard(data,s)
                self.assertEqual(audit['model_rank'],rank([W[int(i)] for i in s]))
                if check['complete']:
                    eligible.append(s)
                    continue
                rival=check['rival']
                weights=[Fraction(rival['kernel'].get(str(j),0)) for j in range(a)]
                weights.extend(Fraction(rival['weights'].get(k,0)) for k in cols)
                y={i:sum(x*h for x,h in zip(weights,t)) for i,t in zip(ids,W)}
                self.assertFalse(any(y[i] for i in s))
                totals=[sum(y[k]*v for k,v in bag.items()) for bag in rival['against']]
                self.assertNotEqual(*totals)
            best=quotient.optimize(data)
            optimum=min(map(score,eligible))
            self.assertEqual(score(best['query']),optimum)
            self.assertEqual(best['optimal'],sum(score(s)==optimum for s in eligible))

    def test_calibration(self):
        data=dict(columns=['z'],base=['a','b'],rows=[
            ['a',2,{'x':1},[0]],['b',2,{'x':1,'y':2},[0]],['c',3,{'x':1,'y':1},[1]]])
        self.assertEqual(quotient.run(data)['certificates'][0]['bag_scale'],2)
        self.assertEqual(quotient.run(data,dict(a=2,b=4,c=4))['delta'],'2')
        self.assertTrue(quotient.run(data,dict(a=2,b=4,c=3))['recoverable'])
        d=dict(data,base=['a','b','c'])
        self.assertEqual(quotient.run(d)['free'],['c'])
        self.assertFalse(quotient.run(d,dict(a='1/3',b='2/3',c=3))['recoverable'])
        with self.assertRaises(ValueError):
            quotient.run(dict(data,base=['a']))
        with self.assertRaises(ValueError):
            quotient.run(dict(data,base=['a','a']))
        with self.assertRaises(ValueError):
            quotient.observe({k:v for k,v in data.items() if k!='base'},['c'],{'other':1})


class Routes(unittest.TestCase):
    def test_all_unions(self):
        r=Random(515)
        for _ in range(16):
            paths=r.sample(list(combinations('abcde',2)),r.randrange(2,7))
            groups={str(i):[] for i in range(3)}
            for t in paths:
                for key in r.sample(list(groups),r.randint(1,2)):
                    groups[key].append(list(t))
            plan=withdraw.solve(groups)
            supports,b=withdraw.menu(groups)
            for enabled in subsets(range(len(paths)))[1:]:
                trace=[sorted(set().union(*(b[i] for i in enabled)))]
                while 'withdraw' in (out:=withdraw.play(plan,trace)):
                    trace.append(any(not supports[i].intersection(out['withdraw']) for i in enabled))
                if len(enabled)>1:
                    self.assertTrue(out['multiple'])
                else:
                    self.assertEqual(enabled,[out['unique']])
            self.assertLessEqual(plan['summary']['joint_lower'],plan['summary']['with_check'])
        with self.assertRaises(ValueError):
            withdraw.solve({'A':[['a'],['a','b']]})

    def test_registration(self):
        self.assertLessEqual(blind.PUBLIC,terms.ARITY.keys())
        self.assertEqual(set(think.main(['schema'])['operations']),set(terms.ARITY))
        with self.assertRaises(ValueError):
            terms.validate(['term:x','examine',['y'],'local',{},None,[]])
        t={'term:u':['term:u','json',[],None,{'file':'experiments/X2/thing.json'}],
           'term:t':['term:t','call',['term:u']]}
        info=horizon.dependencies(t,{'term:u':'x/kg/terms/X3.jsonl','term:t':'x/kg/terms/X4.jsonl'})
        self.assertEqual(info['term:t']['X2'],['term:t','term:u','experiments/X2/thing.json'])
        self.assertEqual(set(info['term:t']),{'X2','X3','X4'})
        t['term:u']=['term:u','call',['term:t']]
        with self.assertRaises(ValueError):
            horizon.dependencies(t,{})

if __name__=='__main__':
    unittest.main()
