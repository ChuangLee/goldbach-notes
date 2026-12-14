"""Solve both the policy and the adversary. Keep the new physical grid separate."""
from collections import Counter
from itertools import permutations

from mine import write
from menu_scale import family,bits,members
from verify import read

import decode
import observer


def table(u):
    return {str(q):[sorted(p) for p in g if bits(p)&~u==0] for q,g in family(4).items() if q<=3}


def action(p,b):
    return [b^sum(((i>>z)&1)<<j for j,z in enumerate(p)) for i in range(16)]


def images(u):
    # Forward map for each public orbit, also the subgroup fixing the mask.
    xs=list(members(u))
    for p in permutations(range(4)):
        for b in range(16):
            perm=action(p,b)
            yield bits(perm[x] for x in xs),perm


def transfer(xs,perm):
    return [xs.index(perm[x]) for x in xs]


def compile_policies():
    old=read('scale-menu')['4']['representatives']
    result=[]
    for r in old:
        if min(map(len,r['menus']))!=3:
            continue
        u=r['u']
        menu=observer.Menu(table(u))
        if len(menu.layers)!=2:
            continue
        compiler=decode.Table(menu)
        syms=[transfer(compiler.xs,p) for v,p in images(u) if v==u and p!=list(range(16))]
        rec=compiler.compile(syms)
        summary=menu.header()
        row=dict(u=u,size=r['size'],fixed=summary['decode_reads'],**rec)
        print(u,r['size'],row['fixed'],row['worst'],row['visited'],len(row['lower']),flush=True)
        result.append(row)
    assert len(result)==37 and sum(r['size'] for r in result)==5384
    return result


def raw(labels):
    # All five patterns occur. Minimum worst depth is 3 even with arbitrary extra
    # insertions. At length one, 111 is the only output sharing no first answer.
    assert len(labels)==3
    return 1 if labels['1'] else 3


def raw_or(labels):
    # Allow the receiver to ask scale 6 as a single question in addition.
    if labels['1']:
        return 1
    if not (labels['2'] or labels['3']):
        return 2
    return 3+int(labels['3'])


def groups(rows):
    lookup={}
    for r in rows:
        u=r['u']
        m=observer.Menu(table(u))
        tree=r['tree']
        for v,p in images(u):
            lookup.setdefault(v,(u,{x:j for j,x in enumerate(p)},m,tree,r['fixed']))
    assert len(lookup)==5384
    return lookup


def stats(c):
    return [[k,v] for k,v in sorted(c.items())]


def evaluate(groups,spec=None):
    from tiles import sites,margins
    import numpy as np
    if spec is None:
        spec=read('decode-plan')['grid']
    data={}
    for name,control in [('real',False),('rotation',True)]:
        totals=Counter()
        costs=Counter()
        records=[]
        for b in spec['bases']:
            for delta in spec['offsets']:
                n=(1<<b)+delta
                x,a,y,fixed=sites(n,control)
                assert not fixed
                t=x//spec['tile']
                sizes=np.bincount(t)
                ends=np.cumsum(sizes)
                report=margins(t,(x>>1)&15,y,len(sizes),4)
                ask=(report[:,0]==2)&np.all(report[:,1:]==1,axis=1)
                totals.update(inputs=1,sites=len(x),nonempty=int(sum(sizes>0)),centered=int(sum(ask)))
                for i in np.flatnonzero(ask):
                    take=slice(ends[i]-sizes[i],ends[i])
                    xx=x[take]
                    public=bits(((xx>>1)&15).tolist())
                    if public not in groups:
                        continue
                    u,back,menu,tree,old=groups[public]
                    safe={back[(v>>1)&15] for v in xx[~a[take]].tolist()}
                    replay=decode.apply(menu.layers,tree,safe)
                    answer=replay['answers']
                    vals=dict(zip(menu.names,menu.evaluate(menu.cuts,safe)))
                    assert answer==vals
                    actual=int(np.sum(a[take]&y[take]))
                    assert answer['1'] or actual
                    price=len(replay['reads'])
                    records.append([n,int(i),public,u,bits(safe),xx[y[take]].tolist(),
                                    actual,[int(v) for v in answer.values()],price])
                    totals.update(strict=1,pairs=actual,forced=int(not answer['1']),fixed=old,raw=3,
                                  stop=raw(answer),extra=raw_or(answer),adaptive=price)
                    costs[price]+=1
        data[name]=dict(totals=totals,costs=stats(costs),records=records)
        print(name,totals,costs,flush=True)
    return data


def all_states(rows):
    levels=Counter()
    costs=Counter()
    totals=Counter()
    for r in rows:
        u=r['u']
        menu=observer.Menu(table(u))
        levels[r['worst']]+=r['size']
        count=peak=0
        v=u
        while True:
            active=frozenset(members(v))
            result=decode.apply(menu.layers,r['tree'],active)
            answer=result['answers']
            assert answer==dict(zip(menu.names,menu.evaluate(menu.cuts,active)))
            price=len(result['reads'])
            peak=max(peak,price)
            count+=price
            costs[price]+=r['size']
            totals.update(inputs=r['size'],raw=3*r['size'],stop=raw(answer)*r['size'],
                          extra=raw_or(answer)*r['size'],fixed=r['fixed']*r['size'],
                          adaptive=price*r['size'])
            if not v:
                break
            v=(v-1)&u
        assert peak==r['worst']
        r['sum']=count
    return dict(totals=totals,worst=stats(levels),costs=stats(costs))


if __name__=='__main__':
    rows=compile_policies()
    all_costs=all_states(rows)
    print(all_costs,flush=True)
    write('decode',dict(cases=rows,all=all_costs))
    write('decode-grid',evaluate(groups(rows)))
