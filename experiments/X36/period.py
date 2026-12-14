"""All complete width-96 cells of the k=6, p<=11 wheel, before primality."""
from collections import Counter,defaultdict
from functools import lru_cache
from math import gcd
from orders import read,emit,summary,ORDERS,compile_graph
from layouts import catalog
from public import members,images


@lru_cache(None)
def stabilizer(u):
    return [p for v,p in images(u) if v==u]


def move(m,p):
    return sum(1<<p[i] for i in members(m))


def inventory(period=2310):
    assert period in (210,2310)
    turns=period//gcd(96,period)
    slot=range(48)
    x=[sum(1<<j for j in slot if gcd(96*t+2*j+1,period)==1) for t in range(turns)]
    y=[sum(1<<j for j in slot if gcd(r-2*j-1,period)==1) for r in range(0,period,2)]
    allowed=catalog()[1]
    phases=Counter()
    example={}
    total=Counter()
    for t,l in enumerate(x):
        for b,h in enumerate(y):
            v=l&h
            f,g,h2=v&65535,(v>>16)&65535,v>>32
            assert not f&g&h2
            a=f|g|h2
            total.update(cells=1,sites=v.bit_count())
            if a not in allowed:
                continue
            u,p=allowed[a]
            dup=move((f&g)|(g&h2)|(h2&f),p)
            key=u,min(move(dup,z) for z in stabilizer(u))
            phases[key]+=1
            example.setdefault(key,[(2*b+96*t)%period,t])
            total.update(strict=1,strict_sites=v.bit_count())
    assert total['cells']==turns*(period//2)
    items=sorted(phases)
    jobs=[tuple(((a>>j)&1)+((d>>j)&1) for j in range(16)) for a,d in items]
    print(period,total,'layouts',len(items),'sites',Counter(sum(c) for c in jobs),flush=True)
    return jobs,dict(period=period,totals=total,
                     cases=[[a,d,phases[(a,d)],*example[a,d]] for a,d in items])


def run():
    periods=(2310,210)
    samples=[inventory(k) for k in periods]
    all_jobs=sorted(set().union(*(set(j) for j,_ in samples)),key=lambda j:(sum(j),j))
    n=len(all_jobs)
    raw=compile_graph(all_jobs,orders=True)
    stats=list(map(int,raw[0].split()))
    print('pooled',stats,n)
    idx={g:[int(raw[2+i+n*j],2) for j in range(3)] for i,g in enumerate(all_jobs)}
    chosen=read('orders')['cuts']['extended']['survive'][0]
    output=[]
    for jobs,view in samples:
        masks=[idx[g] for g in jobs]
        result=summary(masks)
        loss=[[i,j] for i,row in enumerate(masks) for j,b in enumerate(row)
              if not b>>ORDERS.index(chosen)&1]
        counts=[[sum(v[2] for v,w in zip(view['cases'],masks)
                     if not w[j]>>ORDERS.index(order)&1) for j in range(3)]
                for order in [chosen,'16325']]
        print(view['period'],len(result['classes']),result['survive'],len(loss),loss[:3],counts)
        print('keys',len(result['keys']),result['keys'][:3])
        output.append(dict(view,**result,loss=loss,counts=counts))
    emit('period',dict(pooled=stats,distinct=n,test=chosen,results=output))


if __name__=='__main__':
    run()
