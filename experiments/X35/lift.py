"""Learn which first jobs remain viable. Compose conflicts, then test transfers."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import subprocess
import tempfile

from public import read,emit,bits,members
from compile_sites import compile_cpp
import schedule


EXTRA={'meet':[['a','b']],'join':[['a'],['b']]}


def pos(m,n):
    return [list(members(v)) for v in range(1<<n) if m>>v&1 and not any(m>>(v^(1<<i))&1 for i in members(v))]


def dual(m,n):
    return bits(i for i in range(1<<n) if not m>>((1<<n)-1-i)&1)


def active(f,g):
    return dict(a=f,b=g)


def profiles(g):
    a=schedule.Jobs(g,EXTRA)
    # Bench ID order is a,b,meet,join, independent of lexical sorting.
    ids=[a.names.index(j) for j in ('a','b','meet','join')]
    try:
        s=a.universe
        v=a.solve()
        trials={}
        for k in ('raw','expanded'):
            trials[k]=[a.fixed(s,k,i)[0] for i in ids[:2 if k=='raw' else 4]]
        heads=[a.xs[i] for i,_,_,_ in a.price(s)[1]]
        return dict(v,first=trials,heads=heads)
    finally:
        a.close()


def pairs(exe):
    report={}
    it=iter(subprocess.check_output([exe],text=True).splitlines())
    for line in it:
        n,d,c=map(int,line.split())
        freq=Counter()
        classes=[]
        bad=both=0
        for _ in range(c):
            k,r,f,g,free,*costs=map(int,next(it).split())
            first,full,raw,d0,d1=k%16,k//16%16,k//256%4,k//1024%8,k//8192%8
            a,b=pos(f,n),pos(g,n)
            check=profiles(active(a,b))
            scale=2**n//check['mass']
            assert check['loss']['free']*scale==free
            assert [z*scale for y in check['first'].values() for z in y]==costs[:6]
            assert costs[:2]==costs[2:4]==costs[6:8] and costs[2:6]==costs[6:]
            assert (first,full,raw)==(full,first,full&3)
            assert min(costs[:2])==free
            freq[first]+=r
            bad+=r*(raw!=3)
            both+=r*(first.bit_count()==2)
            classes.append(dict(h=first,d0=d0,d1=d1,count=r,example=[f,g],free=free,first=costs[6:]))
        assert sum(freq.values())==(d-2)*(d-3)//2
        report[str(n)]=dict(functions=d,pairs=sum(freq.values()),bad_order=bad,two_good=both,
                            hist=[list(z) for z in sorted(freq.items())],classes=classes)
        print(n,d,sum(freq.values()),bad,both,freq,flush=True)
    return report


def lift(f,g,n,flip):
    left=active(pos(f,n),pos(g,n))
    right=active(pos(dual(g,n),n),pos(dual(f,n),n)) if flip else active(left['b'],left['a'])
    mix=schedule.select(left,right,[n,n+1])
    src=[profiles(o) for o in (left,right)]
    out=profiles(mix)
    assert out['loss']['free']==sum(r['loss']['free'] for r in src)+2*out['mass']
    assert out['heads']==[n,n+1]
    return dict(left=left,right=right,mixed=mix,parts=src,result=out)


def product(plan,report):
    seed=plan['pilot']
    def to_mask(g):
        return bits(j for j in range(32) if any(bits(p)&j==bits(p) for p in g))
    pilot=lift(to_mask(seed['a']),to_mask(seed['b']),5,False)
    assert [pilot['result']['loss'][k] for k in ('free','raw','expanded')]==seed['swap']
    examples=[]
    for r in report['5']['classes']:
        if r['h'].bit_count()==2:
            w=lift(*r['example'],5,True)
            assert w['result']['interrupt']==dict(raw=1,expanded=1)
            examples.append(w)
    best=max(examples,key=lambda w:w['result']['loss']['expanded']-w['result']['loss']['free'])
    print('switch examples',len(examples),best['result']['loss'],flush=True)
    return dict(pilot=pilot,duals=examples,example=best)


def restrict(g,xs):
    return [[p for p in h if set(p)<=xs] for h in g]


def canonical(y,xs):
    # Equal incidence columns can be renamed. Retain the map to the original.
    rows=y[0]+y[1]
    slots=sorted(xs,key=lambda x:(tuple(x not in p for p in rows),x))
    key=tuple(tuple(sorted(bits(slots.index(x) for x in p) for p in h)) for h in y)
    return slots,key


def transfer():
    src=read('../X34/prefix')['research']['groups']
    reports=[]
    addr=[]
    index={}
    alphabet=sorted(set(x for h in src.values() for p in h for x in p))
    lookup={s:i for i,s in enumerate(alphabet)}
    def sets(group):
        return {frozenset().union(*map(frozenset,c)) for t in (1,2) for c in combinations(src[group],t)}
    freq=Counter()
    for a,b in combinations(sorted(src),2):
        groups=src[a],src[b]
        local=Counter()
        instances={}
        for v in sorted({i|j for i in sets(a) for j in sets(b) if len(i|j)<=8},key=lambda w:(len(w),sorted(w))):
            xs,key=canonical(restrict(groups,v),v)
            if key not in index:
                g=active(*[[list(members(m)) for m in h] for h in key])
                n=len(xs)
                assert sorted({x for h in g.values() for p in h for x in p})==list(range(n))
                p=profiles(g)
                lifted=schedule.select(g,active(g['b'],g['a']),[n,n+1])
                s=profiles(lifted)
                index[key]=len(reports)
                reports.append(dict(raw=g,base=p,swap=s))
            i=index[key]
            base=reports[i]['base']
            mix=reports[i]['swap']
            local.update(slices=1,bad_order=int(max(base['first']['raw'])>base['loss']['free']),
                         strict=int(base['loss']['raw']>base['loss']['free']),
                         swap_gap=int(mix['loss']['raw']>mix['loss']['free']),
                         meet_join_gap=int(mix['loss']['expanded']>mix['loss']['free']))
            instances.setdefault(i,[]).append([lookup[k] for k in xs])
        addr.append(dict(pair=[a,b],counts=local,maps=[[i,instances[i]] for i in sorted(instances)]))
        freq.update(local)
        print(a,b,dict(local),len(reports),flush=True)
    return dict(total=freq,unique=len(reports),tables=reports,alphabet=alphabet,addresses=addr)


if __name__=='__main__':
    plan=read('lift-plan')
    with tempfile.TemporaryDirectory() as temp:
        exe=Path(temp)/'pairs'
        compile_cpp(exe,'pairs.cpp')
        report=pairs(exe)
    emit('pairs',report)
    emit('lift',product(plan,report))
    data=transfer()
    emit('research',data)
    print(data['total'],data['unique'],flush=True)
