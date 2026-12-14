"""Reproduce the representation collision, then test a new reading on new widths."""
from itertools import combinations
from collections import Counter
from random import Random
from laws import independent
from mine import write,HERE
import spectrum
import delta
import future
import json


def observables(m):
    """Measure words relative to a recovered corner, with no scale-three answer."""
    s,d=m['words'],m['d']
    cover=[min(len({x&sum(1<<j for j in a) for x in s}) for a in combinations(range(d),k))
           for k in (1,2,3)]
    assert all(x in s and y in s for x,y in m['drop']) and independent(m,2)
    old=[len(s),1,1,int(m['gcd']==1),*cover,d]
    new=[int(any(spectrum.pop(x)==j for x in m['extra'])) for j in range(1,6)]
    return old,new


def episode():
    pair=[spectrum.analyze(6,[0,*spectrum.frame(6),3,t]) for t in (5,7)]
    fields=[observables(m) for m in pair]
    old=[x for x,y in fields]
    rows=[x+y for x,y in fields]
    labels=[int(independent(m,3)) for m in pair]
    assert labels==[0,1] and old[0]==old[1]
    raw=delta.learn(old,labels)
    fix=delta.learn(rows,labels)
    assert raw['collision']==[0,1] and [r['read'] for r in fix['rules']]==[[10]]
    return dict(pair=pair,old=old,rows=rows,labels=labels,raw=raw,fix=fix)


def test(train):
    """One extra of weight 2 plus any one other weight >=2 and <d-1.
    Permute coordinates and complement a subset before recovering the corner.
    """
    rng=Random(34)
    cases=[]
    for d in range(7,11):
        for w in range(2,d-1):
            for i in range(3):
                b=3
                while b==3:
                    b=sum(1<<x for x in rng.sample(range(d-1),w))
                words=[0,*spectrum.frame(d),3,b]
                shift=rng.randrange(1<<d)
                perm=rng.sample(range(d),d)
                K=[shift^sum(((x>>j)&1)<<p for j,p in enumerate(perm)) for x in words]
                m=spectrum.recover(d,K)
                assert m is not None and m['least']==2
                a,r=observables(m)
                y=int(independent(m,3))
                cases.append(dict(d=d,words=sorted(K),features=a+r,answer=y))
    pred=delta.predict(train['fix'],[u['features'] for u in cases])
    assert all(guess==[[u['answer']]] for guess,u in zip(pred,cases))
    return dict(cases=cases,count=len(cases),hit=sum(u['answer'] for u in cases),
                signed=sum(u['features'][3] for u in cases),errors=0)


def system(rows):
    """Transition prices are action counts, not measured CPU or joules."""
    states={}
    pairs=[]
    for n,i,dx,x,y in rows:
        root=str(n)+'/'+str(i)+'/'
        pairs.append([root+'s',root+'c'])
        for branch,price in [('s',x),('c',y)]:
            k=root+branch
            states[k]=[[2,3],{'q=3':[1,k+'3']}]
            states[k+'3']=[True,{'once':[1,k+'!'],'restart':[1,k]}]
            states[k+'!']=[price,{}]
    return dict(states=states,pairs=pairs)


def compare(rows):
    src=system(rows)
    a=future.quotient(src,['q=3','restart'])
    b=future.quotient(src)
    assert all(t is None for t in a['tests'])
    assert all(t==dict(kind='read',path=['q=3','once'],values=[x,y])
               for t,(_,_,_,x,y) in zip(b['tests'],rows))
    assert not any(t[4] for t in rows)
    counter=Counter(str(t['values'][0]) for t in b['tests'])
    return dict(rows=len(rows),states=len(src['states']),root_classes=[
            len({m['classes'][k] for p in src['pairs'] for k in p}) for m in (a,b)],
            partitions=[a['depth'],b['depth']],first=b['tests'][0],
            counts=counter,restricted_same=a['tests'].count(None),least=2)


if __name__=='__main__':
    train=episode()
    val=test(train)
    inp=json.loads((HERE/'twins-check.json').read_text())['checks']
    both={k:compare(r) for k,r in inp.items()}
    print(train['fix'], {k:v for k,v in val.items() if k!='cases'},both)
    write('change',dict(train=train,test=val,actions=both,
                        example=system([inp['real'][0],inp['real'][1],next(r for r in inp['real'] if r[3] is None)])))
