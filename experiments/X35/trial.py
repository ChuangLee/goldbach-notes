"""Replay selected sites. Only after running the policies, fill all audit labels."""
from collections import Counter
from math import isqrt
from public import catalog,read,emit
import schedule


def composite(x):
    return any(x%p==0 for p in range(2,isqrt(x)+1))


def run():
    policies=read('policies')
    index={tuple(p['counts']):i for i,p in enumerate(policies)}
    assert len(index)==len(policies)
    modes=schedule.MODES
    grid=read('public')
    totals={k:Counter() for k in ('real','rotation','old')}
    records=[]
    for r in grid['requests']:
        n,i,sites=r['n'],r['tile'],r['sites']
        k=index[tuple(map(len,sites))]
        p=policies[k]
        probes={m:schedule.follow(p,sites,m,composite) for m in modes}
        y=probes['free']['answers']
        assert all(a['answers']==y for a in probes.values())
        calls=[v['reads'] for v in probes.values()]
        count=dict(zip(modes,map(len,calls)))
        a,b=count['free'],count['fixed']
        ref=count['raw']
        tot=totals[r['mode']]
        tot.update(count)
        tot.update(layouts=1,paid_all=sum(p['counts']),forced=1-y[0],wins=int(a<b),
                   losses=int(a>b),ties=int(a==b),win_raw=int(a<ref),lose_raw=int(a>ref))
        tot.update(expected_scaled=p['loss'][0]*((1<<18)//p['mass']))
        records.append(dict(index=k,values=y,calls=calls))
    # Reveal every other label only now for the pair and truth audit.
    from tiles import sites as physical
    batch={}
    for r,t in zip(grid['requests'],records):
        key=r['n'],r['mode']=='rotation'
        if key not in batch:
            x,a,y,_=physical(*key)
            batch={key:(x,a,y)}
        x,a,y=batch[key]
        tile=x//96==r['tile']
        assert sorted(v for g in r['sites'] for v in g)==x[tile].tolist()
        t['upper']=x[tile&y].tolist()
        t['pairs']=x[tile&y&a].tolist()
        assert t['values'][0] or t['pairs']
        totals[r['mode']].update(pairs=len(t['pairs']))
    return dict(totals=totals,records=records,modes=list(modes))


def summary():
    policies=read('policies')
    orbit=catalog()[0]
    hist=Counter()
    price=Counter()
    for p in policies[:37]:
        mult=orbit[p['u']]
        hist[tuple(p['minimal'])]+=mult
        price.update({k:v*mult for k,v in zip(schedule.MODES,p['loss'])})
        price.update(inputs=p['mass']*mult)
    report=dict(states=sum(p['states'] for p in policies),orbits=price,
                menus=[[list(m),v] for m,v in sorted(hist.items())],
                layouts=len(policies),nodes=sum(len(p['nodes']) for p in policies),
                mass=sum(p['mass'] for p in policies))
    return report


def layout(data):
    # Public information only. The queried bits live in the transcript.
    grid=read('public')['requests']
    j=next(i for i,w in enumerate(data['records']) if grid[i]['mode']=='real'
           and not w['values'][0] and len(w['calls'][0])>2)
    item=data['records'][j]
    r=dict(grid[j],policy=read('policies')[item['index']])
    seen=[]
    for _,x,v in item['calls'][0]:
        assert schedule.advance(r,dict(seen=seen))==dict(ask=x,paid=len(seen))
        seen.append([x,v])
    assert schedule.advance(r,dict(seen=seen))==dict(answers=item['values'],paid=len(seen))
    return r


if __name__=='__main__':
    data=run()
    data['summary']=summary()
    print(data['summary'],flush=True)
    for k,v in data['totals'].items():
        print(k,dict(v),v['expected_scaled']/2**18,flush=True)
    for row in data['records'][:4]:
        print(row['index'],row['values'],list(map(len,row['calls'])),flush=True)
    emit('trial',data)
    emit('layout',layout(data))
