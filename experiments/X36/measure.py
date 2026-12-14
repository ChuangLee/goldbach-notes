"""Visit only purchased lower bits. Reveal and check all labels afterwards."""
from collections import Counter,defaultdict
from itertools import groupby
from operator import itemgetter

from policies import read,emit,policy
import schedule
from trial import composite
from check_sites import orbit
from check_scale import truth,mask
from verify import sample


def collect(data,requests):
    index={tuple(r['counts']):i for i,r in enumerate(data['entries'])}
    log=[]
    for r in requests:
        k=index[tuple(map(len,r['sites']))]
        traces=[]
        paths=[]
        for t in range(3):
            p=policy(data,k,t)
            xs=[]
            for mode in schedule.MODES:
                row=schedule.follow(p,r['sites'],mode,composite)
                if not paths:
                    answer=row['answers']
                assert row['answers']==answer
                path=row['reads']
                if path not in paths:
                    paths.append(path)
                xs.append(paths.index(path))
            traces.append(xs)
        log.append(dict(plan=k,answer=answer,paths=paths,which=traces))
    return log


def audit(data,grid,requests,log):
    # Independent sieve, core, rotation, centered support and integer tables.
    maps=orbit()
    by_key={(r['n'],r['tile'],r['mode']):i for i,r in enumerate(requests)}
    assert len(by_key)==len(requests)
    spec=read('weighted-plan')['grid']
    for b in spec['bases']:
        for a in spec['offsets']:
            n=(1<<b)+a
            isp,xx,rot=sample(n,spec['k'])
            for tile,group in groupby(xx,key=lambda x:x//96):
                if tile<spec['lowerTile']:
                    continue
                xs=list(group)
                for variant in ('real','rotation'):
                    upper=[x for x in xs if isp[n-(x if variant=='real' else rot[x])]]
                    if len(upper)!=2 or (upper[0]//2^upper[1]//2)&15!=15:
                        continue
                    v=mask(x//2%16 for x in xs)
                    if v not in maps:
                        continue
                    i=by_key.pop((n,tile,variant))
                    r,t=requests[i],log[i]
                    _,u,inv=maps[v]
                    assert (r['v'],r['u'])==(v,u)
                    slots=[[] for w in range(16)]
                    for x in xs:
                        slots[inv[x//2%16]].append(x)
                    assert slots==r['sites']
                    active=[c for c in slots if c]
                    used=mask(x//2%16 for x in xs if not isp[x])
                    assert t['answer']==[truth(4,q)[used] for q in (1,2,3)]
                    for j,methods in enumerate(t['which']):
                        p=policy(data,t['plan'],j)
                        for k,a0 in enumerate(methods):
                            counts=Counter()
                            current=p['root'][k]
                            for job,x,answer in t['paths'][a0]:
                                assert current>=0
                                q,w,lo,hi=p['nodes'][current]
                                assert (job,x,answer)==(q,active[w][counts[w]],1-isp[x])
                                counts[w]+=1
                                current=hi if answer else lo
                            assert current==-1-mask(j for j,value in enumerate(t['answer']) if value)
                    t['upper']=upper
                    t['pairs']=[x for x in upper if isp[x]]
                    t['composite']=[x for x in xs if not isp[x]]
                    assert t['answer'][0] or t['pairs']
    assert not by_key


def calls(t,j,k=0):
    return [x for _,x,v in t['paths'][t['which'][j][k]]]


def summarize(data,requests,log,ids):
    c=Counter()
    totals=[[Counter() for _ in range(6)] for j in range(3)]
    touched=[[set() for _ in range(6)] for j in range(3)]
    first={}
    pool=set()
    def compare(name,a,b,i):
        c[name+'_changed']+=a!=b
        if a!=b:
            first.setdefault(name,i)
        if len(a)!=len(b):
            c[name+('_win' if len(a)<len(b) else '_loss')]+=1
            first.setdefault(name+('_win' if len(a)<len(b) else '_loss'),i)
    for i in ids:
        r,t=requests[i],log[i]
        s=[x for g in r['sites'] for x in g]
        pool.update(s)
        c.update(rows=1,paid_all=len(s),composites=len(t['composite']),forced=1-t['answer'][0],
                 pairs=len(t['pairs']),paired=int(bool(t['pairs'])))
        for j in range(3):
            p=policy(data,t['plan'],j)
            for k,tot in enumerate(totals[j]):
                a=calls(t,j,k)
                tot.update(paid=len(a),expected=p['loss'][k if k<4 else 0]*(4**20//p['mass']))
                touched[j][k].update(a)
            compare(f'{j}_fixed',calls(t,j),calls(t,j,3),i)
            compare(f'{j}_raw',calls(t,j),calls(t,j,1),i)
            c[f'{j}_different']+=any(calls(t,j)!=calls(t,j,k) for k in range(1,6))
        compare('high_fair',calls(t,2),calls(t,1),i)
        compare('low_fair',calls(t,0),calls(t,1),i)
    for a,z in zip(totals,touched):
        for row,addresses in zip(a,z):
            row['distinct']=len(addresses)
    c['unique']=len(pool)
    print(len(ids),'forced',c['forced'],'all',c['paid_all'],'pairs',c['pairs'],
          [[z['paid'] for z in v] for v in totals])
    return dict(counts=c,first=first,totals=totals)


def run():
    grid=read('layouts')
    requests=grid['requests']+grid['overflow']
    data=read('policies')
    log=collect(data,requests)
    audit(data,grid,requests,log)
    summary={}
    for name,idx in [('main',range(len(grid['requests']))),
                     ('overflow',range(len(grid['requests']),len(requests))),
                     ('extended',range(len(requests)))]:
        print(name)
        summary[name]={variant:summarize(data,requests,log,[i for i in idx if requests[i]['mode']==variant])
                       for variant in ('real','rotation')}
    return dict(summary=summary,records=log,modes=list(schedule.MODES),scale=4**20)


if __name__=='__main__':
    emit('visits',run())
