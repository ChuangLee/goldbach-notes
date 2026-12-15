"""Remove the paired upper labels. Keep the true lower half and every old report."""
import json
from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import isqrt
from pathlib import Path
import os
import sys

import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(ROOT/'x/kg'))
import exchange
import terms


def read(stem):
    return json.loads((HERE/(stem+'.json')).read_text())


def emit(stem,obj):
    data=(terms.code(obj)+'\n').encode()
    path=HERE/(stem+'.json')
    if os.getenv('X37_CHECK')=='1':
        if path.read_bytes()!=data:
            raise ValueError('changed output '+stem)
        print('verified',stem,sha256(data).hexdigest()[:18],flush=True)
    else:
        path.write_bytes(data)


def specs():
    p=read('plan')
    ref=p['baseline']
    d=sorted(map(sum,combinations([2,4,8,16,32,64,128],5)))
    for arm in ref['arms']:
        yield dict(n=ref['n'],q=ref['q'],k=ref['k'],d=d,arm=arm,world='prime')
    grid=p['transfer']
    for b in grid['bases']:
        for a in grid['offsets']:
            for w in grid['worlds']:
                for t in grid['arms']:
                    yield dict(n=2**b+a,q=grid['q'],k=grid['k'],d=grid['d'],arm=t,world=w)


def primes(n,k):
    flags=np.ones(n,dtype=np.bool_)
    flags[:2]=False
    allowed=np.ones(n,dtype=np.bool_)
    for p in range(2,isqrt(n)+1):
        if flags[p]:
            flags[p*p::p]=False
            if p**k<=n:
                allowed[::p]=False
    return flags,allowed


def digest(bits):
    return sha256(np.packbits(bits,bitorder='little').tobytes()).hexdigest()


def build(spec,*,legacy_diagonal=False):
    n,k,q,D=(spec[k] for k in ('n','k','q','d'))
    assert n%2==0 and all(d%2==0 and 0<d<=n//4 for d in D) and len(D)<=50
    m=q if spec['arm']=='colored' else 1
    flags,allow=primes(n,k)
    y=np.flatnonzero(allow[n//2:n-1])+n//2
    x=n-y
    c=y%q
    h=flags[y].copy()
    assert h.sum()==flags[n//2:n-1].sum()
    if spec['world']=='rotation':
        for r in np.unique(c):
            where=c==r
            h[where]=np.roll(h[where],1)
    # The diagonal pairs the selected bit with itself. It has no fixed
    # lower prime partner, even when N/2 happened to be composite.
    targets=flags[x] if legacy_diagonal else flags[x] | (y==n//2)
    imp=targets&h
    visible=np.zeros(len(y),dtype='bool')
    word=np.zeros(len(y),dtype=np.int64)
    for i,d in enumerate(D):
        z=np.maximum(1,x-d)
        bit=flags[z]
        word|=bit.astype('int64')<<i
        visible |= (m%z==0)&bit
    key=(word*2+targets)*q+c
    values,group,counts=np.unique(key,return_inverse=True,return_counts=True)
    group=group.reshape(-1)
    selected=np.bincount(group[h],minlength=len(values))
    rows=[]
    for v,t,u in zip(map(int,values),map(int,counts),map(int,selected)):
        j,a=divmod(v,q)
        bits,positive=divmod(j,2)
        links=[str(d)+'/'+str(a%m) for i,d in enumerate(D) if bits>>i&1]
        rows.append([str(v),str(a),links,t,u,positive])
    info=dict(candidates=len(y),cells=len(rows),entries=int(h.sum()),before=int(imp.sum()),
              visible=list(map(int,y[visible&imp])),original=digest(h))
    return rows,info,(y,h,group)


def apply(cells,arr,edits):
    y,h,group=arr
    # Take the first eligible entries in increasing physical order, never a new pairing.
    changes=np.array([edits.get(k,0) for k,*_ in cells],dtype=np.int64)
    where=np.where(h,changes[group]<0,changes[group]>0)
    ids=where.nonzero()[0]
    idx=ids[np.argsort(group[ids],kind='stable')]
    gs=group[idx]
    start=np.bincount(gs,minlength=len(cells)).cumsum()
    before=np.r_[0,start[:-1]]
    used=idx[np.arange(len(idx))-before[gs]<np.abs(changes[gs])]
    assert len(used)==np.abs(changes).sum()
    b=h.copy()
    b[used]=~b[used]
    return b,np.sort(y[used])


def process(spec,selected=None):
    rows,summary,arr=build(spec)
    sol=exchange.solve(rows) if selected is None else selected(rows,summary,arr)
    out=dict(spec=spec,summary=summary,certificate=sol)
    if sol['status']=='attained':
        b,used=apply(rows,arr,sol['edits'])
        out.update(support=digest(b),changes=sha256(used.astype('<u4').tobytes()).hexdigest())
    return rows,out


def summary(rows):
    groups={}
    for item in rows:
        spec=item['spec']
        case='old' if spec['n']==261976 else str(spec['n'].bit_length()-1)
        k='-'.join((case,spec['arm'],spec['world']))
        t=groups.setdefault(k,Counter())
        c=item['certificate']
        v=len(item['summary']['visible'])
        t.update(n=1,before=c['before'],lower=c['lower'],visible=v,changed=c.get('changed',0),
                 exact=int(c.get('after')==v),attained=int(c['status']=='attained'),
                 private_cut=int(c['status']=='private-cut'),forced=int(v>0),lost=c['lost'])
    return groups


def run():
    records=[]
    for i,spec in enumerate(specs()):
        data,r=process(spec)
        records.append(r)
        if i<2:
            print(r['summary'],str(r['certificate'].get('cut'))[:120],flush=True)
        if i in (0,3):
            emit('cells-'+str(i),data)
    stats=summary(records)
    for k,v in stats.items():
        print(k,dict(v),flush=True)
    emit('private',dict(stats=stats,records=records))


if __name__=='__main__':
    run()
