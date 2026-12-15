"""Compile actual Goldbach panels to vectors of Boolean quadratics."""
from collections import Counter
from hashlib import sha256
import json
from math import isqrt
import os
from pathlib import Path
import sys

import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(ROOT/'x/kg'))
import section
import terms


def read(k):
    return json.loads((HERE/(k+'.json')).read_bytes())


def emit(k,v):
    data=(terms.code(v)+'\n').encode()
    file=HERE/(k+'.json')
    if os.getenv('X38_CHECK')=='1':
        if file.read_bytes()!=data:
            raise ValueError('changed '+k)
        print('verified',k,sha256(data).hexdigest()[:15],flush=True)
    else:
        file.write_bytes(data)


def table(x,k,v):
    P=np.ones(v+1,dtype=bool)
    P[:2]=False
    ok=np.ones_like(P)
    for p in range(2,isqrt(v)+1):
        if P[p]:
            P[p*p::p]=False
            if p**k<=x:
                ok[::p]=False
    return P,ok


def problem(x,deltas,q,k):
    S=[x+d for d in deltas]
    m=x//2
    v=max(S)
    P,allowed=table(x,k,v)
    allowed[:m]=False
    allowed[v-1:]=False
    pinned={s-p for s in S for p in range(2,q+1) if q%p==0 and P[p]}
    assert min(pinned,default=v)>v-m
    allowed[list(pinned)]=False
    fixed=P.copy()
    fixed[allowed]=False
    fixed[v-1:]=False
    count={str(s)+'/'+str(a):0 for s in S for a in range(q)}
    def key(s,y):
        return str(s)+'/'+str(y%q)
    for y in sorted(pinned):
        for s in S:
            count[key(s,y)]+=int(fixed[y] and s-y>=2 and fixed[s-y])
    # Only the thin strip can have two live endpoints. Retain singletons.
    near=np.flatnonzero(allowed[:v-m+1])
    cells=[]
    cross=[]
    address={}
    for y in map(int,near):
        links=[]
        for s in S:
            z=s-y
            if z==y:
                cross.append([str(y),str(y),key(s,y)])
            elif allowed[z]:
                if z<y:
                    cross.append([str(z),str(y),key(s,y)])
            elif fixed[z]:
                links.append(key(s,max(y,z)))
        address[str(y)]=np.array([y])
        cells.append([str(y),str(y%q),links,1,int(P[y])])
    y=np.flatnonzero(allowed[v-m+1:])+(v-m+1)
    word=np.zeros(len(y),dtype=np.int64)
    for i,s in enumerate(S):
        z=s-y
        word|=((z>=2)&P[z]).astype('int64')<<i
    code=q*word+(y%q)
    group=np.argsort(code,kind='stable')
    blocks,start,size=np.unique(code[group],return_index=True,return_counts=True)
    for t,i,n in zip(map(int,blocks),map(int,start),map(int,size)):
        ys=y[group[i:i+n]]
        w,a=divmod(t,q)
        name='w'+str(t)
        address[name]=ys
        links=[key(s,a) for j,s in enumerate(S) if (w>>j)&1]
        cells.append([name,str(a),links,n,int(P[ys].sum())])
    data=dict(cells=cells,cross=cross,fixed=count)
    return data,(P,fixed,address,S,m,q)


def physical(meta,program,at):
    P,fixed,address,S,m,q=meta
    labels=fixed.copy()
    for name,n in program['base'].items():
        labels[address[name][:n]]=True
    for left,i,right,h,t in at['moves']:
        a,b=address[left][i:i+t],address[right][h:h+t]
        assert labels[a].all() and not labels[b].any()
        labels[a]=False
        labels[b]=True
    assert all(int(labels[y].sum())==at['selected'].get(k,0) for k,y in address.items())
    return labels


def totals(out,S):
    z=Counter()
    for j,v in out.items():
        z[int(j.split('/')[0])]+=v
    return [z[s] for s in S]


def grid():
    opt=read('plan')['box']
    for tag,xs in [('design',opt['design']),('heldout',[2**b+a for b in opt['heldout'] for a in opt['offsets']])]:
        for x in xs:
            for d in opt['centers']:
                yield tag,(x,d,opt['Q'],opt['k'])


def requests(program,S):
    low,high=program['low'],program['high']
    yield 'floor',{}
    yield 'top',high
    for i,s in enumerate(S):
        yield 'erase'+str(i),{k:v for k,v in high.items() if not k.startswith(str(s)+'/')}
    yield 'interior',{k:v+(int(sha256(k.encode()).hexdigest(),16)%(high[k]-v+1)) for k,v in low.items()}
    for i,s in enumerate(S):
        yield 'solo'+str(i),{k:v for k,v in high.items() if k.startswith(str(s)+'/')}


def run():
    stats={}
    rows=[]
    for index,(tag,spec) in enumerate(grid()):
        data,meta=problem(*spec)
        P,fixed,address,S,m,q=meta
        if index<3:
            emit('model-'+str(index),data)
        compiled=section.solve(data)
        status=compiled['status']
        c=stats.setdefault(tag+'/'+','.join(map(str,spec[1])),Counter())
        c.update(cases=1,**{status:1})
        trial=dict(spec=spec,tag=tag,program=compiled,hashes={})
        if status in ('box','partial'):
            size=compiled['linear_cut']['value']
            c.update(switches=size,pins=sum(compiled['low'].values()))
            for name,coords in requests(compiled,S):
                replay=section.replay(data,compiled,coords)
                b=physical(meta,compiled,replay)
                trial['hashes'][name]=sha256(np.packbits(b,bitorder='little').tobytes()).hexdigest()
        rows.append(trial)
        if tag=='design':
            print(index,status,totals(compiled['actual'],S),totals(compiled['low'],S),
                  totals(compiled.get('high',{}),S),flush=True)
    print(stats)
    emit('boxes',dict(stats=stats,records=rows))


if __name__=='__main__':
    run()
