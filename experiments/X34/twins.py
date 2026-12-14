"""Try both equal-spectrum representations at the same sites.
Each candidate family is a function of the lower half alone.
"""
from collections import Counter
from functools import lru_cache
import hashlib
from itertools import combinations
import json

import numpy as np
from tiles import HERE,PLAN,W,write,sites
from lift import report
import spectrum
import atlas
import terms

SPEC=json.loads((HERE/'twins-plan.json').read_text())
assert PLAN['k']==SPEC['k'] and SPEC['tile']==W and SPEC['bits']==list(range(1,6))


def axes(words):
    g=spectrum.split8(words)
    return spectrum.arrange(g,31)


def choose(x,lower):
    t=x//W
    starts=np.searchsorted(t,np.arange(t[-1]+2))
    letter=(x>>1)&31
    size=np.bincount(t[~lower])
    for i in np.flatnonzero(size==8).tolist():
        a,b=map(int,starts[i:i+2])
        K=letter[a:b][~lower[a:b]].tolist()
        profile=spectrum.split8(K)
        if profile:
            # Nine precommitted differences. Remaining within-arm permutations
            # neither add nor remove a realizable difference.
            s,o,r,p=profile
            codes=[s^o^u^v for u in r for v in p]
            assert len(set(codes))==9 and not (set(codes)&{u^v for u in K for v in K})
            yield i,a,b,K,profile,codes


def run(n,control,models):
    x,l,r,fixed=sites(n,control)
    selected=list(choose(x,l))
    results=Counter(tiles=int(len(np.unique(x//W))),selected=len(selected),bits=0,two=0,
                    zero_xor=0,baseline=0,hits=0,pairs=0,stationary=fixed)
    hits=[]
    for i,a,b,K,profile,codes in selected:
        block=((x[a:b]>>1)&31).tolist()
        right=r[a:b].astype(int).tolist()
        d,dx=report(block,right)
        results['bits']+=(b-a).bit_length()+5*(d==2)
        if d!=2:
            continue
        results['two']+=1
        baseline=all(u^v!=dx for u,v in combinations(K,2))
        results.update(zero_xor=int(dx==0),baseline=int(baseline))
        assert (dx in codes)==(baseline and dx!=0)
        if dx not in codes:
            continue
        src=spectrum.arrange(profile,dx)
        for name in ('star','cycle'):
            truth=spectrum.transport(src,axes(models[name]['words']))
            assert {truth[j] for j in K}==set(models[name]['words'])
            assert all(sum(v*(truth[u]>>j&1) for u,v in zip(block,right))==1 for j in range(5))
        pairs=int((l[a:b]&r[a:b]).sum())
        assert pairs>=1
        hits.append([i,dx,pairs])
        results.update(hits=1,pairs=pairs)
    return dict(n=n,stats=dict(results),hits=hits,
                design=hashlib.sha256(json.dumps(selected,separators=(',',':')).encode()).hexdigest())


def batch():
    from contextlib import closing
    with closing(atlas.connect()) as db:
        models=terms.evaluate(db,'term:twins')['value']
    grid=[(1<<p)+a for p in SPEC['bases'] for a in SPEC['offsets']]
    assert len(set(grid))==64
    both=dict(model=models,plan=hashlib.sha256((HERE/'twins-plan.json').read_bytes()).hexdigest())
    for label,control in [('real',False),('rotation',True)]:
        rows=[run(n,control,models) for n in grid]
        total={k:sum(r['stats'][k] for r in rows) for k in rows[0]['stats']}
        total['sums']=sum(bool(r['hits']) for r in rows)
        print(label,total)
        both[label]=dict(total=total,runs=rows)
    assert [r['design'] for r in both['real']['runs']]==[r['design'] for r in both['rotation']['runs']]
    return both


if __name__=='__main__':
    write('twins',batch())
