"""Read the two costs of a composite by its leaves; compare to raw recompilation."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from random import Random
from time import process_time
import json

from public import emit,read
from lift import EXTRA,active
from schedule import Jobs,select,combine,profile

OPT=dict(extra=EXTRA)


def stamp(v):
    return sha256(json.dumps(v,sort_keys=True,separators=(',',':')).encode()).hexdigest()


def direct(g,p):
    # Check the stronger invariant of a composite: no optimal first probe
    # can be useless to even one offered job.
    w=profile(g,p)
    assert not any(k.endswith('_relief') for k in w)
    a=Jobs(g,p['extra'])
    try:
        assert all(license==a.expanded for _,license,_,_ in a.price(a.universe)[1])
    finally:
        a.close()
    return w


def fold(items):
    while len(items)>1:
        items=[combine(x,y) for x,y in zip(items[::2],items[1::2])]+(items[-1:] if len(items)%2 else [])
    return items[0]


def timed(label,fn):
    start=process_time()
    result=fn()
    print(label,'cpu',round(process_time()-start,6),flush=True)
    return result


def transfer():
    index=read('research')
    source=[(w['raw'],active(w['raw']['b'],w['raw']['a'])) for w in index['tables']]
    raw=timed('leaf profiles',lambda:[(profile(a,OPT),profile(b,OPT)) for a,b in source])
    via=timed('merge',lambda:[combine(x,y) for x,y in raw])
    check=timed('from scratch',lambda:[profile(select(a,b,[8,9]),OPT) for a,b in source])
    assert check==via
    costs=Counter()
    exceptions=[]
    for i,(row,(x,y),z) in enumerate(zip(index['tables'],raw,via)):
        for w,tag in ((x,'base'),(z,'swap')):
            ref=row[tag]
            costs[tag+'_states']+=ref['states']
            assert Fraction(*w['mean'])==Fraction(ref['loss']['free'],ref['mass'])
            for name in ('raw','expanded'):
                assert min(w[name].values())==ref['interrupt'][name]
        if 'literal' in x or 'raw_relief' in x or 'expanded_relief' in x:
            exceptions.append([i,x])
    # No issue of canonical names colliding: each entry of via has already
    # folded its two questions with their actual common renaming.
    order=[i for group in index['addresses'] for i,instances in group['maps'] for _ in instances]
    forest=[via[i] for i in order]
    hits=Counter()
    for i,w in zip(order,forest):
        hits.update(slices=1,bad_order=max(raw[i][0]['raw'].values()),strict=min(raw[i][0]['raw'].values()),
                    swap_gap=min(w['raw'].values()),meet_join_gap=min(w['expanded'].values()))
    assert hits==index['total']
    tree=timed('fold all swaps',lambda:fold(forest))
    assert tree['raw']=={k:max(x['raw'][k] for x in forest) for k in tree['raw']}
    assert tree['expanded']=={k:max(x['expanded'][k] for x in forest) for k in tree['expanded']}
    print(hits,costs,tree,flush=True)
    return dict(total=hits,distinct=len(check),states=costs,leaves_sha=stamp(raw),
                swapped_sha=stamp(check),exceptional=exceptions,root=tree)


def edge():
    src=read('lift')['pilot']
    left,right=src['left'],src['right']
    x,y=profile(left,OPT),profile(right,OPT)
    lift=combine(x,y)
    assert lift==direct(select(left,right,[5,6]),OPT)
    literal=[]
    for i in range(6):
        side=active([[i]],[[i]])
        for a,b in ((left,side),(side,left)):
            p=combine(profile(a,OPT),profile(b,OPT))
            assert p==direct(select(a,b,[6,7]),OPT)
            assert (p['raw']['a']==0)==(i==1)
        literal.append(p)
    deep=combine(x,y,dict(double=63))
    q=lift
    for _ in range(63):
        q=combine(q,q)
    assert q==deep
    return dict(left=x,right=y,pilot=lift,literals=literal,deep=deep,leaves=2**64)


def challenges():
    rng=Random(357011)
    results=[]
    kinds=Counter()
    for m in range(1,4):
        names='abc'[:m]
        p=dict(extra=({'all':[list(names)],'any':[[k] for k in names]} if m>1 else {}))
        for j in range(40):
            n=2+j%3
            def draw():
                if rng.randrange(5)==0:
                    x=rng.randrange(n)
                    return {k:[[x]] for k in names}
                return {k:[sorted(rng.sample(range(n),rng.randint(1,n))) for _ in range(rng.randint(1,4))]
                        for k in names}
            a,b,c,d=(draw() for _ in range(4))
            ac=select(a,b,[n,n+1])
            bd=select(c,d,[n+2,n+3])
            x,y,z,t=(profile(g,p) for g in (a,b,c,d))
            v,h=combine(x,y),combine(z,t)
            assert v==direct(ac,p) and h==direct(bd,p)
            w=combine(v,h)
            whole=select(ac,bd,[n+4,n+5])
            assert w==direct(whole,p)
            results.append([a,b,c,d,w])
            kinds.update(leaf_pairs=2,nested=1,literal=sum('literal' in f for f in (x,y,z,t)))
        print(m,kinds,flush=True)
    return dict(counts=kinds,sha=stamp(results))


if __name__=='__main__':
    r=transfer()
    emit('hierarchy',dict(transfer=r,boundary=edge(),challenges=challenges()))
