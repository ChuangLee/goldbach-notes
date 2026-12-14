"""Public upper reports only. Keep real and rotated identities out of the grid."""
from collections import Counter
from math import prod
from snap import HERE,sys,read,emit
sys.path.insert(1,str(HERE.parent/'X35'))
from public import blocks,catalog
from transfer import contract


def run():
    from tiles import sites
    plan=read('weighted-plan')
    assert contract()==plan['contract']
    spec=plan['grid']
    assert all(read('../X35/plan')['grid'][k]==spec[k] for k in ('d','k','tile'))
    records=[]
    dropped=[]
    costs={}
    fresh=set()
    for mode in ('real','rotation'):
        totals=Counter()
        for b in spec['bases']:
            for k in spec['offsets']:
                n=(1<<b)+k
                x,_,y,fixed=sites(n,mode=='rotation')
                assert not fixed
                which=x//spec['tile']>=spec['lowerTile']
                stats,tasks=blocks(n,x[which],y[which],mode)
                totals.update(stats)
                totals.update(full=len(x))
                for r in tasks:
                    counts=list(map(len,r['sites']))
                    if sum(counts)>20 or prod(c+2 for c in counts if c)>16000000:
                        dropped.append(r)
                    else:
                        records.append(r)
                        fresh.update(x for xs in r['sites'] for x in xs)
        costs[mode]=totals
        print(mode,totals)
    old=read('../X35/public')['requests']
    assert min(fresh)>max(r['n']//2 for r in old)
    return dict(counts=costs,requests=records,overflow=dropped,unique=len(fresh))


def layouts(grid):
    orbit=catalog()[0]
    seen=set()
    for u in orbit:
        counts=tuple((u>>j)&1 for j in range(16))
        seen.add(counts)
        yield counts
    for r in grid['requests']:
        counts=tuple(map(len,r['sites']))
        if counts not in seen:
            seen.add(counts)
            yield counts


if __name__=='__main__':
    data=run()
    print('unique',data['unique'],'overflow',len(data['overflow']))
    layout=list(layouts(data))
    print('layout',len(layout),'states',sum(prod(c+2 for c in g if c) for g in layout))
    print('sizes',Counter(sum(g) for g in layout))
    emit('layouts',data)
