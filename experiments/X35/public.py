"""Public request construction. The planner never sees lower labels."""
from collections import Counter,defaultdict
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(HERE.parent/'X34'))
from menu_scale import family,bits,members
from decode_scale import images

def read(name):
    return json.loads((HERE/(name+'.json')).read_text())

def emit(name,obj):
    import os
    f=HERE/(name+'.json')
    data=(json.dumps(obj,ensure_ascii=False,separators=(',',':'),sort_keys=True)+'\n').encode()
    if os.environ.get('X35_CHECK')=='1':
        if data!=f.read_bytes():
            raise ValueError('different replay of '+str(f))
        print('verified',name,sha256(data).hexdigest()[:16],flush=True)
    else:
        f.write_bytes(data)


@lru_cache(None)
def catalog():
    raw=read('../X34/decode')['cases']
    refs={r['u']:r['size'] for r in raw}
    look={}
    for u in refs:
        for v,p in images(u):
            look.setdefault(v,(u,{x:i for i,x in enumerate(p)}))
    assert Counter(u for u,_ in look.values())==refs and len(look)==5384
    return refs,look


@lru_cache(None)
def clauses(u):
    return tuple(tuple(sorted(bits(p) for p in g if bits(p)&~u==0)) for q,g in sorted(family(4).items()))


def blocks(n,x,y,mode):
    import numpy as np
    from tiles import margins
    spec=read('plan')['grid']
    t=x//spec['tile']
    d=spec['d']
    sizes=np.bincount(t)
    ends=np.cumsum(sizes)
    report=margins(t,(x>>1)&15,y,len(sizes),d)
    ask=(report[:,0]==2)&np.all(report[:,1:]==1,axis=1)
    samples=[]
    for i in np.flatnonzero(ask):
        take=slice(ends[i]-sizes[i],ends[i])
        xs=x[take].tolist()
        v=bits((j>>1)&15 for j in xs)
        if v not in catalog()[1]:
            continue
        samples.append(request(n,int(i),xs,mode))
    return dict(inputs=1,sites=len(x),nonempty=int(sum(sizes>0)),centered=int(sum(ask)),strict=len(samples)),samples


def request(n,i,xs,mode):
    v=bits((j>>1)&15 for j in xs)
    u,back=catalog()[1][v]
    sites=defaultdict(list)
    for j in xs:
        sites[back[(j>>1)&15]].append(j)
    return dict(n=n,tile=i,mode=mode,v=v,u=u,sites=[sites[j] for j in range(16)])


def sample():
    from tiles import sites
    grid=read('plan')['grid']
    tasks=[]
    old=[(132042,234),(526132,1548),(526132,2318),(264020,1015)]
    for n,i in old:
        x,_,_,_=sites(n,False)
        tasks.append(request(n,i,x[x//96==i].tolist(),'old'))
    totals={}
    for mode in ('real','rotation'):
        count=Counter()
        for b in grid['bases']:
            for k in grid['offsets']:
                n=(1<<b)+k
                x,_,y,fixed=sites(n,mode=='rotation')
                assert not fixed
                stats,batch=blocks(n,x,y,mode)
                count.update(stats)
                tasks.extend(batch)
        totals[mode]=count
    return totals,tasks


if __name__=='__main__':
    data,tasks=sample()
    print(data,len(tasks))
    print(Counter(sum(map(len,r['sites'])) for r in tasks))
    print(Counter(max(map(len,r['sites'])) for r in tasks))
    print(Counter((r['u'],tuple(map(len,r['sites']))) for r in tasks).most_common(2))
    print('count of layouts',len(set(tuple(map(len,r['sites'])) for r in tasks)))
    for r in sorted(tasks,key=lambda r:sum(map(len,r['sites'])),reverse=True)[:4]:
        print(r['u'],list(map(len,r['sites'])))
    emit('public',dict(counts=data,requests=tasks))
