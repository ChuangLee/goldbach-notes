"""Remove both wheel and interval. Match all strict supports with arbitrary duplicate words."""
from collections import Counter
from functools import reduce
from operator import and_
from policies import read,emit,compile_graph,mask
from period import stabilizer,move,catalog
from orders import accepted,ORDERS,FULL
import terms


def shapes():
    orbit,_=catalog()
    for u,weight in orbit.items():
        group=stabilizer(u)
        assert weight*len(group)==384
        free={u}
        d=u
        while d:
            d=(d-1)&u
            free.add(d)
        while free:
            subset=free.pop()
            images={move(subset,p) for p in group}
            free.difference_update(images)
            yield u,min(images),len(images)*weight


def jobs(cases):
    return [tuple(((v>>j)&1)+((d>>j)&1) for j in range(16)) for v,d,n in cases]


def check_period(rows):
    for result in read('period')['results']:
        for g in result['classes']:
            for i,j in g['rows']:
                v,d=result['cases'][i][:2]
                assert rows[v,d][j]==int(g['mask'],16)


def describe(cases,entries):
    order=['23156','51236']
    fail=Counter()
    first={}
    sizes=Counter()
    masks=Counter()
    accepted_on=[FULL]*3
    all_at_once=FULL
    for (u,d,n),row in zip(cases,entries):
        pick=order[u.bit_count()==15]
        combined=reduce(and_,row)
        sizes[combined.bit_count()]+=n
        all_at_once &= combined
        for j,t in enumerate(row):
            masks[t]+=n
            accepted_on[j]&=t
            if not (t>>ORDERS.index(pick)&1):
                fail[str(j)]+=n
                first.setdefault(str(j),[u,d,pick,hex(t)])
    return dict(rule=order,loss=fail,first=first,common=accepted(all_at_once),
                by_prior=list(map(accepted,accepted_on)),sizes=sizes,
                masks={hex(t):n for t,n in masks.items()})


def run():
    cases=sorted(shapes())
    total=sum(w for u,d,w in cases)
    assert total==10149888
    inputs=jobs(cases)
    n=len(cases)
    print(n,total,max(map(sum,inputs)),flush=True)
    raw=compile_graph(inputs,orders=True)
    states,edges,labels=map(int,raw[0].split())
    print(states,edges,labels,flush=True)
    assert len(raw)==2+3*n
    entries=[[int(raw[2+i+j*n],2) for j in range(3)] for i in range(n)]
    check_period({(u,d):r for (u,d,_),r in zip(cases,entries)})
    answer=describe(cases,entries)
    print('loss',dict(answer['loss']),answer['first'],'sizes',answer['sizes'])
    print('counts',len(answer['masks']),list(map(len,answer['by_prior'])))
    vocabulary=sorted(set(k for r in entries for k in r))
    # Preserve the complete response for every case, with deterministic case generation.
    out=dict(states=states,edges=edges,labels=labels,classes=n,layouts=total,
             test=answer,sha256=terms.digest(cases),vocabulary=list(map(hex,vocabulary)),
             rows=[[vocabulary.index(t) for t in row] for row in entries])
    emit('envelope',out)


def load():
    raw=read('envelope')
    cases=sorted(shapes())
    assert raw['sha256']==terms.digest(cases)
    vs=[int(t,16) for t in raw['vocabulary']]
    return cases,[[vs[i] for i in r] for r in raw['rows']]


if __name__=='__main__':
    run()
