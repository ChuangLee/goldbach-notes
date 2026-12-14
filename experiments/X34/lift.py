"""Preselect finite address maps from one half, then ask the other half.
The sorted map and the union use the same raw total and the same five bits.
Full labels and full bit sums are confined to the subsequent audit.
"""
from collections import Counter
from functools import reduce
from itertools import combinations
import hashlib
import json
from operator import xor

import numpy as np
from tiles import sites,HERE,write,W,PLAN
import spectrum

P=json.loads((HERE/'lift-plan.json').read_text())
assert P['tile']==W and P['k']==PLAN['k'] and P['bits']==list(range(1,6))
MODEL=spectrum.create([3,4])


def choose(x,lower):
    key=x//W
    letters=(x>>1)&31
    # Unit capacity for a word would suffice. Retain all physical copies.
    available=~lower
    masks=np.zeros(int(key[-1])+1,dtype='int64')
    np.bitwise_or.at(masks,key[available],1<<letters[available])
    starts=np.searchsorted(key,np.arange(len(masks)+1))
    for i,m in enumerate(masks.tolist()):
        if spectrum.pop(m)!=7:
            continue
        g=spectrum.six([v for v in range(32) if m>>v&1])
        if g:
            c,z=g
            yield i,int(starts[i]),int(starts[i+1]),c,z,spectrum.affine(c,z)


def report(word,b):
    d=sum(b)
    return d,(reduce(xor,(w for w,v in zip(word,b) if v)) if d==2 else None)


def decide(c,z,first,d,dx):
    if d!=2:
        return False,None,False
    fixed=first[dx]^first[0]==31
    order=spectrum.align(c,z,dx)
    # Compare with an ordinary pair enumeration given exactly the same bits.
    baseline=dx!=0 and all(x^y!=dx for x,y in combinations([*c,z],2))
    return fixed,order,baseline


def run(n,control):
    x,l,r,stationary=sites(n,control)
    design=list(choose(x,l))
    hits=[]
    stats=Counter(tiles=int(len(np.unique(x//W))),maps=len(design),stationary=stationary,
                  fixed=0,union=0,baseline=0,right_bits=0,pairs=0,two=0)
    for i,a,b,c,z,first in design:
        letters=((x[a:b]>>1)&31).tolist()
        right=r[a:b].astype(int).tolist()
        d,dx=report(letters,right)
        stats['right_bits']+=(b-a).bit_length()+5*(d==2)
        stats['two']+=int(d==2)
        fixed,order,baseline=decide(c,z,first,d,dx)
        assert (order is not None)==baseline and (not fixed or baseline)
        if not order:
            continue
        # Audit with information unavailable to decide().
        mapping=spectrum.affine(order,z)
        cols=[mapping[w] for w in letters]
        assert sorted({u for u,f in zip(cols,l[a:b]) if not f})==MODEL['words']
        totals=[sum(v*(u>>j&1) for u,v in zip(cols,right)) for j in range(5)]
        assert totals==[1]*5
        g=int((l[a:b]&r[a:b]).sum())
        assert g>0
        stats.update(fixed=int(fixed),union=1,baseline=int(baseline),pairs=g)
        hits.append(dict(i=i,dx=dx,order=order,z=z,first=fixed,pairs=g))
    return dict(n=n,stats=dict(stats),hits=hits,
                chosen=hashlib.sha256(json.dumps(design,separators=(',',':')).encode()).hexdigest())


def batch():
    grids=[(1<<j)+a for j in P['bases'] for a in P['offsets']]
    assert len(set(grids))==len(grids)==64
    out=dict(model=MODEL,plan=hashlib.sha256((HERE/'lift-plan.json').read_bytes()).hexdigest())
    for k,ctrl in [('real',False),('rotation',True)]:
        rows=[run(n,ctrl) for n in grids]
        tot={j:sum(r['stats'][j] for r in rows) for j in rows[0]['stats']}
        tot.update(sums=sum(bool(r['hits']) for r in rows),eligibility_violations=0)
        out[k]=dict(total=tot,runs=rows)
        print(k,tot)
    assert all(a['chosen']==b['chosen'] and a['stats']['maps']==b['stats']['maps']
               for a,b in zip(out['real']['runs'],out['rotation']['runs']))
    return out


if __name__=='__main__':
    write('lift',batch())
