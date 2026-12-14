"""Count and operate on the quotient of the frozen premise graph."""
from collections import Counter
from random import Random
from mine import write,atlas
from verify import read
import observe
import logic
import pivotal
import terms
from test_pivotal import check_small,check_menus


def residual(block):
    """No minimal cuts. After adding A, keep the remaining minimal demands."""
    atoms=sorted(block.atoms)
    seen=set()
    groups=Counter()
    for mask in range(1<<len(atoms)):
        a={x for i,x in enumerate(atoms) if mask>>i&1}
        needs=tuple(logic.minimal(p-a for p in block.paths))
        groups[len(needs)]+=1
        seen.add(needs)
    assert len(seen)==pivotal.Memory(block.paths).size(0)
    return [len(atoms),len(seen),sorted(groups.items())]


def dormant(m):
    """Max price among A and A+x that both fail. For each block a losing
    configuration extends to the complement of a minimal cut. Price is
    monotone in A. Every other losing block contributes zero to this price.
    """
    best=[]
    price={}
    for b in m.parts:
        for h in b.cuts:
            for x in sorted(b.atoms-h):
                a=b.atoms-h-{x}
                r=len(b.cheapest(a,x)&a)
                best.append((-r,len(a),x,sorted(a)))
                price[x]=max(r,price.get(x,0))
    neg,_,x,raw=min(best)
    other=sorted(raw+[x])
    w=m.witness(raw,other)
    assert not (m.truth(raw) or m.truth(other))
    assert w['price']==-neg and w['wins']==1
    ops=[['erase',i] for i in w['erase']]+[['add',i] for i in w['add']]
    low=w['price']-1
    assert m.pack(raw,low)==m.pack(other,low)
    runs=[pivotal.solve(m.paths,dict(t=w['price'],start=z,ops=ops)) for z in [raw,other]]
    assert [row[-1]['answer'] for row in runs]==[False,True]
    assert all(not s['answer'] for row in runs for s in row[:-1])
    return dict(left=raw,right=other,hidden=low,pivot=x,opening=w,ops=ops,
                maxima=sorted(Counter(price.values()).items()),never_dormant=sorted(m.atoms-price.keys()),
                codes=[[r[0]['packet'],r[-1]['packet']] for r in runs])


def replay(m):
    seed=34006
    rng=Random(seed)
    order=sorted(m.atoms)
    states=ops=erasures=changed=0
    fingerprints=[]
    for t in (0,1,2,5,6,22,55,56):
        for k in range(12):
            a=set(rng.sample(order,k*len(order)//12))
            packet=m.pack(a,t)
            i=t
            for j in range(13):
                v=m.unpack(packet)
                assert a<=v and m.pack(a,i)==packet==m.pack(v,i)
                assert any(p<=a for p in m.paths)==m.truth(v)
                states+=1
                changed+=a!=v
                fingerprints.append(packet)
                if j==12:
                    break
                x=rng.choice(order)
                if i and rng.randrange(3):
                    packet=m.step(packet,['erase',x])
                    i-=1
                    erasures+=1
                    a.discard(x)
                else:
                    packet=m.step(packet,['add',x])
                    a.add(x)
                ops+=1
    return dict(seed=seed,checked=states,updates=ops,erases=erasures,nonidentity=changed,
                digest=terms.digest(fingerprints))


if __name__=='__main__':
    spec=read('erase-plan')
    sha,data,*_=observe.snapshot(spec['base'])
    paths=pivotal.checked_context(logic.Context(*data),'rev:R0')
    m=pivotal.Memory(paths)
    sizes=m.count()
    print(sha,{k:v for k,v in sizes.items() if k not in ('components','levels')},flush=True)
    print([s for s in sizes['levels'] if s[0] in [0,1,2,5,6,22,56]],flush=True)
    case=dormant(m)
    print(case['pivot'],case['left'],case['opening']['price'],case['maxima'],flush=True)
    out=dict(base=sha,goal='rev:R0',tree=max(c[0] for c in data[2]),paths=paths,
             sizes=sizes,hidden=case,walk=replay(m),four=check_small(),menus=check_menus(),
             residual=[residual(b) for b in m.parts])
    write('revision',out)
    print(out['walk'],out['four'],out['menus'])
