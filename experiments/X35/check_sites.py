"""Independent formulas, classifications, address sets and lower bounds."""
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import permutations
import json
from pathlib import Path
import subprocess
import sys
import tempfile

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'X34'))
from check_scale import mask,members,truth
from verify import sample


def read(name):
    return json.loads((HERE/(name+'.json')).read_text())


@lru_cache(None)
def columns(u):
    xs=list(members(u))
    return [sum(truth(4,q)[mask(xs[i] for i in members(a))]<<k for k,q in enumerate((1,2,3,5,6)))
            for a in range(1<<len(xs))]


def check(p,exe):
    u=p['u']
    m=[x for x in p['counts'] if x]
    assert mask(j for j,v in enumerate(p['counts']) if v)==u
    src=[len(m),*m,*columns(u),*p['root'],len(p['nodes'])]
    for node in p['nodes']:
        src.extend(node)
    text=' '.join(map(str,src))+'\n'
    lines=subprocess.check_output([exe],text=True,input=text).splitlines()
    (price,menus,states),*stats=[list(map(int,s.split())) for s in lines]
    assert states==p['states'] and menus==p['menus']
    assert p['mass']==1<<sum(m)
    assert p['interrupt']==[0,0] and p['loss']==[price]*4
    assert len(stats)==6 and all(a[0]==price for a in stats)
    assert sum(1<<k for k in range(32) if any(k&j==j for j in p['minimal']))==menus
    assert all(a==b or a&b!=a for a in p['minimal'] for b in p['minimal'])
    return stats


def orbit():
    refs={}
    # Construct the inverse word permutation with forward coordinate images.
    for r in read('../X34/decode')['cases']:
        u=r['u']
        count=0
        for image in permutations([8,4,2,1]):
            idx=[sum(image[j] for j in members(t)) for t in range(16)]
            rank=[image.index(1<<j) for j in range(4)]
            for flip in range(16):
                a=[v^flip for v in idx]
                v=mask(a[j] for j in members(u))
                if v not in refs or (rank,flip)<refs[v][0]:
                    count+=v not in refs
                    refs[v]=((rank,flip),u,dict(zip(a,range(16))))
        assert count==r['size']
    assert len(refs)==5384
    return refs


def address(p,r,safe,expected):
    active=[g for g in r['sites'] if g]
    for calls,start in zip(expected['calls'],p['root']):
        counts=Counter()
        node=start
        for q,x,answer in calls:
            assert node>=0
            j,i,a,b=p['nodes'][node]
            assert (q,x,answer)==(j,active[i][counts[i]],int(x in safe))
            counts[i]+=1
            node=b if answer else a
        assert node== -1-mask(j for j,v in enumerate(expected['values']) if v)


def tile(n,i,xs,mode,upper,prime,lookup,pairs,plans):
    v=mask(x//2%16 for x in xs)
    if v not in lookup:
        return
    _,u,back=lookup[v]
    sites=[[] for _ in range(16)]
    for x in xs:
        sites[back[x//2%16]].append(x)
    safe={x for x in xs if not prime[x]}
    a=mask(x//2%16 for x in safe)
    response=[truth(4,q)[a] for q in (1,2,3)]
    ireal=[x for x in upper if prime[x]]
    record,trace=next(pairs)
    assert record==dict(mode=mode,n=n,tile=i,v=v,u=u,sites=sites)
    assert trace['values']==response and trace['upper']==upper and trace['pairs']==ireal
    assert response[0] or ireal
    p=plans[trace['index']]
    assert p['counts']==list(map(len,sites))
    address(p,record,safe,trace)
    return trace,p


def audit_grid(plans,report):
    source=read('public')
    ref=orbit()
    assert len(report['records'])==len(source['requests'])
    pairs=iter(zip(source['requests'],report['records']))
    totals=defaultdict(Counter)
    def enter(n,i,xs,upper,mode):
        ans=tile(n,i,xs,mode,upper,flag,ref,pairs,plans)
        if ans:
            row,p=ans
            c=totals[mode]
            calls=row['calls']
            assert len(calls)==6
            r=[(x,b) for j,x,b in calls[0]]
            assert all([(x,b) for j,x,b in call]==r for call in calls)
            c.update({k:len(s) for k,s in zip(report['modes'],calls)})
            c.update(layouts=1,ties=1,pairs=len(row['pairs']),paid_all=len(xs),
                     expected_scaled=p['loss'][0]*((1<<18)//p['mass']),forced=1-row['values'][0])
        return bool(ans)
    spec=read('plan')['grid']
    for n,i in [(132042,234),(526132,1548),(526132,2318),(264020,1015)]:
        flag,x,_=sample(n,spec['k'])
        xs=[v for v in x if v//96==i]
        assert enter(n,i,xs,[v for v in xs if flag[n-v]],'old')
    for mode in ('real','rotation'):
        c=Counter()
        for b in spec['bases']:
            for k in spec['offsets']:
                n=(1<<b)+k
                flag,x,rot=sample(n,spec['k'])
                tiles=defaultdict(list)
                for v in x:
                    tiles[v//spec['tile']].append(v)
                c.update(inputs=1,sites=len(x),nonempty=len(tiles))
                for i,xs in tiles.items():
                    upper=[v for v in xs if flag[n-(v if mode=='real' else rot[v])]]
                    if len(upper)==2 and sum(v//2%16 for v in upper)==15:
                        c['centered']+=1
                        c['strict']+=enter(n,i,xs,upper,mode)
        assert c==source['counts'][mode]
    assert next(pairs,None) is None
    for k,c in totals.items():
        assert c==Counter(report['totals'][k])
    return dict(totals)


if __name__=='__main__':
    policies=read('policies')
    trial=read('trial')
    coverage=Counter()
    metrics=[]
    with tempfile.TemporaryDirectory() as temp:
        exe=Path(temp)/'verify'
        subprocess.run(['c++','-O3','-std=c++17','-Wall','-Wextra',str(HERE/'verify_sites.cpp'),'-o',exe],check=True)
        for i,p in enumerate(policies):
            metrics.append(check(p,exe))
            coverage.update(states=p['states'],assignments=p['mass'],nodes=len(p['nodes']))
            if i%10==0:
                print(i,coverage,flush=True)
    print(coverage,flush=True)
    verified=audit_grid(policies,trial)
    print(verified,flush=True)
    # Import the project's writer only after all independent assertions.
    from public import emit
    emit('check',dict(coverage=coverage,totals=verified,policies=metrics))
