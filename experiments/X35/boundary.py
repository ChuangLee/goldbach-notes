"""Count all labeled six-address failures and reprice the minimum examples."""
from collections import Counter
from functools import lru_cache
from itertools import permutations
from pathlib import Path
import subprocess
import tempfile

from public import emit,read
from compile_sites import compile_cpp
from lift import pos,active,dual,profiles
from six import permute


def transformations(n):
    for p in permutations(range(n)):
        yield [sum(((x>>i)&1)<<p[i] for i in range(n)) for x in range(1<<n)]


def check_sweep(six):
    # Ordered C++ pass keeps actual constrained prices on every proper subcube.
    # The NumPy pass only keeps masks of viable first jobs (modulo permutation).
    with tempfile.TemporaryDirectory() as temp:
        exe=Path(temp)/'pairs'
        compile_cpp(exe,'pairs.cpp')
        rows=subprocess.check_output([exe,'all'],text=True).splitlines()
    actual={}
    for line in rows:
        if line.startswith('W '):
            f,g,h,k,c=map(int,line.split()[1:])
            pair=f|(h<<32),g|(k<<32)
            assert pair not in actual
            actual[pair]=c
    totals=list(map(int,rows[-1].split()[1:]))
    assert rows[-1].startswith('V ')
    expected=[sum(r[2] for r in six['children'])]
    names=['cheaper','other','raw','expanded']
    for key in names:
        expected.append(sum(size*stats.get(key,0) for f,g,size,stats in six['children']))
    assert totals==expected
    expected={}
    for mapping in transformations(5):
        t=mapping+[i+32 for i in mapping]
        for r in six['hard']:
            expected[permute(r['f'],t),permute(r['g'],t)]=r['free']
    assert actual==expected and len(actual)==totals[-1]
    # Restore the identity of the distinguished coordinate, both branches
    # and both question names. Remove duplicates with multiple obstructions.
    pairs={}
    for i in range(6):
        def swap(x):
            return x^((1<<i)|32) if (x>>i^x>>5)&1 else x
        t=[swap(x) for x in range(64)]
        for (f,g),price in actual.items():
            a,b=permute(f,t),permute(g,t)
            for u,v in [(a,b),(dual(a,6),dual(b,6))]:
                assert v&u in (u,v) and u!=v
                for key in ((u,v),(v,u)):
                    assert pairs.setdefault(key,price)==price
    todo=set(pairs)
    classes=[]
    maps=list(transformations(6))
    while todo:
        a,b=min(todo)
        members=set()
        for u,v in ((a,b),(dual(a,6),dual(b,6))):
            for t in maps:
                f,g=permute(u,t),permute(v,t)
                members.update(((f,g),(g,f)))
        assert members<=todo and all(pairs[k]==pairs[a,b] for k in members)
        todo-=members
        classes.append(dict(example=[a,b],price=pairs[a,b],ordered=len(members)))
    return dict(blocked=totals[0],marked=dict(zip(names,totals[1:])),ordered=len(pairs),
                unordered=len(pairs)//2,classes=classes)


def independent(g,n):
    # Intentionally no truth masks, table groups, derivatives or cofactor ids.
    # Count the true rows of each question among completions of a transcript.
    def answer(paths,x):
        return any(all(x>>i&1 for i in p) for p in paths)
    rows=[]
    for x in range(1<<n):
        a,b=answer(g['a'],x),answer(g['b'],x)
        rows.append((a,b,a and b,a or b))

    @lru_cache(None)
    def state(xs):
        pop=tuple(sum(rows[x][j] for x in xs) for j in range(4))
        live=[j for j,c in enumerate(pop) if 0<c<len(xs)]
        moves=[]
        if live:
            for i in range(n):
                s=tuple(x for x in xs if not x>>i&1)
                if not 0<len(s)<len(xs):
                    continue
                r=tuple(x for x in xs if x>>i&1)
                ok=[j for j in live if 2*sum(rows[x][j] for x in s)!=pop[j]]
                if ok:
                    moves.append((i,s,r,ok))
        return live,moves

    @lru_cache(None)
    def plan(xs,menu,held):
        live,moves=state(xs)
        if not live:
            return 0,0
        # Lexicographic minimization. Negative menu means interruptible.
        scores=[]
        for _,s,r,ok in moves:
            for j in ok:
                if j>=abs(menu):
                    continue
                stop=int(held in live and held!=j)
                if stop and menu>0:
                    continue
                u,v=plan(s,menu,j)
                a,b=plan(r,menu,j)
                scores.append((len(xs)+u+a,stop+max(v,b)))
        return min(scores)
    xs=tuple(range(1<<n))
    costs={}
    for key,k in (('raw',2),('expanded',4)):
        free,t=plan(xs,-k,None)
        costs[key]=dict(free=free,interrupt=t,unbroken=plan(xs,k,None)[0],
                        held=[plan(xs,k,j)[0] for j in range(k)])
    labels=Counter(int(a)*2+int(b) for a,b,_,_ in rows)
    report=profiles(g)
    assert report['mass']==len(xs)
    for k,v in costs.items():
        assert (v['free'],v['interrupt'],v['unbroken'],v['held'])==(
            report['loss']['free'],report['interrupt'][k],report['loss'][k],report['first'][k])
    state.cache_clear()
    plan.cache_clear()
    return dict(groups=g,prices=costs,labels=[labels[j] for j in range(4)],heads=report['heads'])


def verify():
    d=read('six')
    tally=check_sweep(d)
    for r in d['hard']:
        g=active(pos(r['f'],6),pos(r['g'],6))
        chk=profiles(g)
        assert chk['loss']['free']==r['free']<chk['loss']['expanded']
        assert chk['heads']==[i for i,(v,w) in enumerate(r['probes']) if v==r['free']]
        assert chk['interrupt']==dict(raw=1,expanded=1)
    r=d['hard'][29]
    a,b=pos(r['f'],6),pos(r['g'],6)
    r=next(s for s in d['examples'] if s['heads']==12)
    raw=independent(active(pos(r['f'],6),pos(r['g'],6)),6)
    small=independent(active(a,b),6)
    full=independent(active(a+[[i,6] for i in range(1,6)],b+[[6]]),7)
    assert min(full['labels'])>0 and min(raw['labels'])>0 and small['labels'].count(0)==1
    assert [r['prices']['expanded']['interrupt'] for r in (raw,small,full)]==[0,1,1]
    assert raw['prices']['raw']['interrupt']==1
    print(tally['marked'],tally['unordered'],len(tally['classes']),flush=True)
    return dict(counts=tally,raw=raw,small=small,full=full)


if __name__=='__main__':
    emit('boundary',verify())
