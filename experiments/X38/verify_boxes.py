"""Inspect certificates at the original integer addresses. No row compiler."""
from collections import Counter,defaultdict
from hashlib import sha256
import json
from math import gcd
import os
from pathlib import Path
import numpy as np


HERE=Path(__file__).resolve().parent


def read(k):
    return json.loads((HERE/(k+'.json')).read_text())


def emit(k,obj):
    file=HERE/(k+'.json')
    raw=(json.dumps(obj,separators=(',',':'),sort_keys=True)+'\n').encode()
    if os.getenv('X38_CHECK')=='1':
        assert file.read_bytes()==raw
    else:
        file.write_bytes(raw)


def sieve(n):
    P=np.zeros(n+1,dtype=bool)
    P[2]=True
    P[3::2]=True
    p=3
    while p*p<=n:
        if P[p]:
            P[p*p::2*p]=False
        p+=2
    return P


def digest(b):
    return sha256(np.packbits(b,bitorder='little').tobytes()).hexdigest()


def count(B,s,q):
    ok=B[2:s//2+1]&B[s-2:s//2-1:-1]
    y=s-2-np.flatnonzero(ok)
    return {str(s)+'/'+str(i):v for i,v in enumerate(np.bincount(y%q,minlength=q).tolist())}


def tally(B,S,q):
    return {j:a for s in S for j,a in count(B,s,q).items()}


def requests(p,S):
    low,top=p['low'],p['high']
    yield 'floor',low
    yield 'top',top
    for i,s in enumerate(S):
        axis=lambda j:int(j.split('/')[0])==s
        yield 'solo'+str(i),{j:(v if axis(j) else low[j]) for j,v in top.items()}
        yield 'erase'+str(i),{j:(low[j] if axis(j) else v) for j,v in top.items()}
    yield 'interior',{j:low[j]+int.from_bytes(sha256(j.encode()).digest(),'big')%(v-low[j]+1)
                      for j,v in top.items()}


def verify(row):
    p=row['program']
    x,d,q,k=row['spec']
    m=x//2
    S=[x+t for t in d]
    v=max(S)
    P=sieve(v)
    assert tally(P,S,q)==p['actual']
    y=np.arange(m,v-1)
    for r in range(2,x):
        if r**k>x:
            break
        if P[r]:
            y=y[y%r!=0]
    assert int(P[y].sum())==int(P[m:v-1].sum())
    # Deduce direct disclosures from observed cells, with no primality
    # test on a hidden site. Lower endpoint s-y is forced by gcd.
    locked={}
    for name,a in p['actual'].items():
        s,b=map(int,name.split('/'))
        g=gcd(s-b,q)
        if g>1:
            assert a in (0,1)
            if P[g] and (s-g)%q==b:
                t=s-g
                assert t not in locked or locked[t]==a
                locked[t]=a
            else:
                assert a==0
    fixed=np.zeros_like(P)
    fixed[:m]=P[:m]
    for t,a in locked.items():
        assert P[t]==a
        fixed[t]=a
    assert tally(fixed,S,q)==p['low']
    B=np.bincount(y[P[y]]%q,minlength=q)
    def capacity(sites,counts):
        # A row usable with zero linear answers can only have fewer
        # choices once cross terms are restored.
        hit=np.zeros(len(sites),dtype=bool)
        for s in S:
            w=s-sites
            hit|=(w==sites)|((w>=2)&(w<m)&P[w])
        spare=np.bincount(sites[~hit]%q,minlength=q)
        return {str(i):int(t) for i,t in enumerate(counts-spare) if t>0}
    public=capacity(y,B)
    rest=y[~np.isin(y,list(locked))]
    paid=B-np.bincount(np.array([t%q for t,a in locked.items() if a],dtype=int),minlength=q)
    assert not (paid<0).any()
    out=dict(pin=sum(p['low'].values()),status=p['status'],raw_excess=public)
    if p['status']=='forced':
        assert capacity(rest,paid)==p['excess'] and p['excess']
        # These samples still force a pair after forgetting every pin.
        assert public
        return out
    assert p['status'] in ('box','partial')
    # Reconstruct linear words by looking at all physical complements.
    ids=defaultdict(list)
    near=rest[rest<=v-m]
    for i in near:
        ids[str(i)]=np.array([i])
    far=rest[rest>v-m]
    key=far%q
    for j,s in enumerate(S):
        key+=q*(1<<j)*(P[s-far]&(far<=s-2))
    for z in np.unique(key):
        ids['w'+str(z)]=far[key==z]
    base=fixed.copy()
    for name,n in p['base'].items():
        assert 0<=n<=len(ids[name])
        base[ids[name][:n]]=True
    assert tally(base,S,q)==p['low']
    changed=np.zeros_like(P)
    possible=base.copy()
    for label,word in p['words'].items():
        amount=0
        for a,i,b,j,n in word:
            A,D=ids[a][i:i+n],ids[b][j:j+n]
            assert len(A)==len(D)==n and n>0 and min(i,j)>=0
            assert base[A].all() and not base[D].any() and ((A-D)%q==0).all()
            assert not changed[A].any() and not changed[D].any()
            changed[A]=changed[D]=True
            possible[D]=True
            amount+=n
        assert p['low'][label]+amount==p['high'][label]
    # Every simultaneous upper-upper cross term with a variable endpoint
    # must vanish, except a diagonal which is linear on bits.
    for s in S:
        u=np.flatnonzero(changed)
        z=s-u
        assert not ((z>=m)&(u!=z)&possible[z]).any()
    for label,word in p['words'].items():
        s0,r=map(int,label.split('/'))
        for a,i,b,j,n in word:
            A,D=ids[a][i:i+n],ids[b][j:j+n]
            assert (D%q==r).all()
            for s in S:
                z=s-D
                live=(z==D)|((z>=2)&(z<m)&P[z])
                assert (live==(s==s0)).all()
    assert int(changed.sum())==2*sum(p['high'][k]-v for k,v in p['low'].items())
    if p['status']=='box':
        assert p['actual']==p['high']
    paths={}
    for name,at in requests(p,S):
        fresh=base.copy()
        for k,word in p['words'].items():
            num=at[k]-p['low'][k]
            for a,i,b,j,n in word:
                t=min(n,num)
                fresh[ids[a][i:i+t]]=False
                fresh[ids[b][j:j+t]]=True
                num-=t
            assert num==0
        assert np.array_equal(B,np.bincount(y[fresh[y]]%q,minlength=q))
        assert tally(fresh,S,q)==at
        paths[name]=digest(fresh)
    assert paths==row['hashes']
    out.update(replays=len(paths),switches=int(changed.sum())//2,sites=len(rest))
    return out


def run():
    results=[verify(r) for r in read('boxes')['records']]
    totals=Counter()
    for r in results:
        totals.update(status_checks=1,replays=r.get('replays',0),switches=r.get('switches',0),
                      forced_no_pins=bool(r['raw_excess']))
    excess=[sum(v['raw_excess'].values()) for v in results if v['raw_excess']]
    print('checked',dict(totals),'excess',min(excess),max(excess))
    emit('box-audit',dict(totals=totals,records=results))


if __name__=='__main__':
    run()
