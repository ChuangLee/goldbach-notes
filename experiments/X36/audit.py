"""Independent exhaustive cylinder audit, without symmetry reduction."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import prod

from policies import read,emit,mask
from check_scale import truth,members
from public import clauses,catalog
from schedule import Jobs


@lru_cache(None)
def labels():
    # Integer fillings by direct enumeration, apart from the production basis.
    q=[truth(4,k) for k in (1,2,3,5,6)]
    return bytes(sum(p<<j for j,p in enumerate(v)) for v in zip(*q))


@lru_cache(None)
def possible(positive,active,w):
    y=labels()
    m=active^w
    remaining=m
    ok=0
    live=y[positive]^y[positive|active]
    while True:
        source=positive|m
        ok|=y[source]^y[source|w]
        if not m or ok==live:
            return ok
        m=(m-1)&remaining


def verify(entries,nodes):
    y=labels()
    inputs=leaves=steps=0
    seen=set()
    expected=[[0]*4 for _ in range(3)]
    strict=[0]*3
    orbit=catalog()[0]
    assert {r['u'] for r in entries[:37]}==set(orbit)
    for number,row in enumerate(entries):
        priority=[1<<'12356'.index(q) for q in row.get('priority','16325')]
        counts=row['counts']
        start=mask(counts)
        double=mask(counts,2)
        bits=list(members(start))
        size=sum(counts)
        assert start==row['u'] and size==len(bits)+double.bit_count()
        inputs+=1<<size
        for j,(p,(u,d)) in enumerate(zip(row['prices'],[(1,4),(1,2),(3,4)])):
            assert p['mass']==d**size
            assert p['interrupt']==[0,0]
            assert p['loss'][0]==p['loss'][1]==p['loss'][2]<=p['loss'][3]
            if number<37:
                strict[j]+=orbit[start]*(p['loss'][0]<p['loss'][3])
                for k in range(4):
                    expected[j][k]+=p['loss'][k]*orbit[start]*(4**15//p['mass'])
            for mode,root in enumerate(p['root']):
                stack=[(root,0,start,double,0,0,1)]
                total=price=0
                while stack:
                    t,positive,active,dup,old,len_,weight=stack.pop()
                    live=y[positive]^y[positive|active]
                    if t<0:
                        assert not live and -1-t==y[positive]&7
                        leaves+=1
                        mass=weight*d**(size-len_)
                        total+=mass
                        price+=mass*len_
                        continue
                    assert live
                    seen.add(t)
                    q,i,no,yes=nodes[t]
                    w=1<<bits[i]
                    assert w&active and no<t and yes<t
                    legal=possible(positive,active,w)
                    assert legal and len_<size
                    if mode==0:
                        assert q==0
                    else:
                        m=1<<(1,2,3,5,6).index(q)
                        assert m&legal
                        if mode in (1,4):
                            assert m&7
                        if live&old:
                            assert m==old
                        if mode==3:
                            assert m==next(b for b in priority if live&b)
                        old=m
                    steps+=1
                    stack.append((no,positive,active if dup&w else active^w,dup&~w,old,len_+1,weight*(d-u)))
                    stack.append((yes,positive|w,active^w,dup&~w,old,len_+1,weight*u))
                assert total==p['mass'] and price==p['loss'][mode if mode<4 else 0]
    assert seen==set(range(len(nodes)))
    return dict(inputs=inputs,nodes=len(seen),leaves=leaves,steps=steps,repriced=len(entries)*18,
                strict=strict,orbit_weighted_cost=expected,scale=4**15)


def paths(row):
    copies=[[i*2+t for t in range(n)] for i,n in enumerate(row['counts'])]
    return {str(j+1):[list(combo) for s in g for combo in product(*(copies[k] for k in members(s)))]
            for j,g in enumerate(clauses(row['u'])[:3])}


def small(entries):
    # Reprice all small problems with a full truth table over *physical* sites.
    stats=Counter()
    for i,row in enumerate(entries):
        if sum(row['counts'])>10:
            continue
        stats['layouts']+=1
        for p,(u,d) in zip(row['prices'],[(1,4),(1,2),(3,4)]):
            groups=paths(row)
            a=Jobs(groups,{'5':[['2','3']],'6':[['2'],['3']]},['1','6','3','2'],[u,d,1])
            try:
                v=a.solve()
                assert all(Fraction(c,a.mass)==Fraction(b,p['mass']) for c,b in zip(v['loss'].values(),p['loss']))
                assert list(v['interrupt'].values())==p['interrupt']
                assert a.accept(a.universe,0)[0]==p['menus']
                stats.update(checked=1,states=v['states'],atoms=len(a.xs))
            finally:
                a.close()
    return stats


if __name__=='__main__':
    data=read('policies')
    report=verify(data['entries'],data['nodes'])
    print('leaves',report,flush=True)
    report['independent']=small(data['entries'])
    print(report['independent'],flush=True)
    emit('audit',report)
