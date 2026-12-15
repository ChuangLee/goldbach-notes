"""Replay the physical witnesses from scratch, without the solver or row builder."""
from hashlib import sha256
from itertools import combinations
import json
from math import gcd
import os
from pathlib import Path

import numpy as np


HERE=Path(__file__).resolve().parent


def read(stem):
    return json.loads((HERE/(stem+'.json')).read_bytes())


def screen(n,k):
    # Odd subscripts j correspond to 2*j+1.
    odd=np.ones(n//2,dtype=bool)
    odd[0]=False
    ok=np.ones(n,dtype=bool)
    ok[::2]=False
    j=1
    while (2*j+1)**2<=n:
        if odd[j]:
            p=2*j+1
            odd[2*j*(j+1)::p]=False
            if p**k<=n:
                ok[::p]=False
        j+=1
    primes=np.zeros(n,dtype=bool)
    primes[2]=True
    primes[1::2]=odd
    ok[:n//2]=False
    ok[-1]=False
    return primes,ok


def count(b,t):
    # Include the midpoint once. Endpoints 0,1 are always empty.
    return int(np.count_nonzero(b[2:t//2+1]&b[t-2:t//2-1:-1]))


def digest(b):
    return sha256(np.packbits(b,bitorder='little').tobytes()).hexdigest()


def reconstruct(r):
    c,s,info=(r[x] for x in ('certificate','spec','summary'))
    n,q,D=s['n'],s['q'],s['d']
    P,ok=screen(n,s['k'])
    src=P.copy()
    src[-1]=False
    if s['world']=='rotation':
        for a in range(q):
            sites=q*np.where(ok[a::q])[0]+a
            if sites.size:
                src[sites[1:]]=P[sites[:-1]]
                src[sites[0]]=P[sites[-1]]
    y=ok.nonzero()[0]
    assert len(y)==info['candidates'] and digest(src[y])==info['original']
    assert count(src,n)==info['before']==c['before']
    assert int(src[n//2:].sum())==info['entries']
    codes=np.zeros_like(y)
    for d in reversed(D):
        x=n-d-y
        codes=2*codes+(P[x]&(x>=2))
    paired=P[n-y]
    paired[y==n-y]=True
    idx=(2*codes+paired)*q+y%q
    left={int(k):v for k,v in c['edits'].items()}
    assert not any(v==0 for v in left.values())
    dst=src.copy()
    for site,key in zip(y.tolist(),idx.tolist()):
        if key in left and src[site]==(left[key]<0):
            dst[site]=not src[site]
            left[key]+=1 if src[site] else -1
            if not left[key]:
                del left[key]
                if not left:
                    break
    assert not left
    assert digest(dst[y])==r['support']
    flip=np.flatnonzero(dst!=src)
    assert len(flip)==c['changed'] and ok[flip].all()
    assert sha256(flip.astype('<u4').tobytes()).hexdigest()==r['changes']
    return src,dst,flip,P


def audit(r,probe=None):
    c,s,info=(r[x] for x in ('certificate','spec','summary'))
    n,q,D=s['n'],s['q'],s['d']
    m=q if s['arm']=='colored' else 1
    src,dst,flip,P=reconstruct(r)
    assert (dst[:n//2]==P[:n//2]).all() and not dst[-1]
    assert all(src[n//2+i::q].sum()==dst[n//2+i::q].sum() for i in range(q))
    # Recompute every full sum, including unchanged lower-lower pairs.
    earlier=[count(src,n-d) for d in D]
    assert earlier==[count(dst,n-d) for d in D]
    def channels(d,b,mod):
        # Index by the lower primes, independent of any forward incidence word.
        x=np.flatnonzero(P[2:n//2-d+1])+2
        y=n-d-x
        return np.bincount(y[b[y]]%mod,minlength=mod)
    reported=[]
    pins={}
    for d in D:
        a=channels(d,src,m)
        assert np.array_equal(a,channels(d,dst,m))
        reported.extend(a.tolist())
        for i in range(m):
            g=gcd(n-d-i,m)
            if g>1 and a[i]:
                y=n-d-g
                assert a[i]==1 and P[g] and src[y] and dst[y] and y%m==i
                if P[n-y]:
                    pins.setdefault(y,[]).append([d,i,g])
    assert sorted(pins)==info['visible']
    assert len(pins)==count(dst,n)==c['lower']==c['after']
    trace=dict(n=n,world=s['world'],arm=s['arm'],full=earlier,pins=pins,center=c['after'],
               diagonal=[int(b[n//2]) for b in (src,dst)],changed=len(flip),
               added_composites=int(np.count_nonzero(dst[flip]&~P[flip])),
               channels=len(reported),counts=sha256(np.array(reported,dtype='<u4').tobytes()).hexdigest())
    if probe is not None:
        a,b=channels(probe,src,q),channels(probe,dst,q)
        trace['extra']=[[i,int(a[i]),int(b[i])] for i in range(q) if a[i]!=b[i]]
    return trace


def old_case(spec):
    n,q,D=spec['n'],spec['q'],spec['d']
    P,ok=screen(n,spec['k'])
    P[2]=False
    h=np.zeros_like(P)
    h[1::2]=np.unpackbits(np.frombuffer((HERE.parent/'M39/hole.bin').read_bytes(),np.uint8),
                          bitorder='little')[:n//2]
    diff=h!=P
    assert np.count_nonzero(diff)==6856
    assert count(P,n)==1610 and count(h,n)==0
    assert all(count(P,n-d)==count(h,n-d) for d in D)
    return dict(changed=int(diff.sum()),below=int(diff[:n//2].sum()),
                added_excluded=int((diff&h&~ok)[n//2:].sum()),
                added_upper=int((diff&h)[n//2:].sum()),
                residue_changed=sum(int(P[n//2+i::q].sum())!=int(h[n//2+i::q].sum()) for i in range(q)))


def run():
    private=read('private')['records']
    shared=read('shared')
    assert len(private)==98 and len(shared['records'])==35
    first=private[0]['spec']
    assert first['d']==sorted(sum(g) for g in combinations([2,4,8,16,32,64,128],5))
    a=[audit(r) if r['certificate']['status']=='attained' else None for r in private]
    holes=[i for i,v in enumerate(a) if v is None]
    assert holes==[0,1,5]
    assert [private[i]['spec'] for i in holes]==[r['spec'] for r in shared['records'][:3]]
    b=[audit(r,2 if i==1 else None) for i,r in enumerate(shared['records'])]
    assert b[1]['extra']==shared['extra']
    assert len({json.dumps(r['spec'],sort_keys=True) for r in private+shared['records'][3:]})==130
    extra={k:audit(shared[k]) for k in ('rebuilt','totals')}
    for k in extra:
        assert shared[k]['spec']['d']==[2]+first['d']
    obj=dict(original=old_case(first),private=a,shared=b,**extra)
    data=(json.dumps(obj,separators=(',',':'),sort_keys=True)+'\n').encode()
    path=HERE/'verified.json'
    if os.getenv('X37_CHECK')=='1':
        assert path.read_bytes()==data
    else:
        path.write_bytes(data)
    valid=[r for r in a+b+list(extra.values()) if r]
    print('verified',len(valid),'channels',sum(r['channels'] for r in valid),
          'full',sum(len(r['full']) for r in valid),'original',obj['original'])
    print('probe',shared['extra'],'pins',extra['rebuilt']['pins'],'totals',extra['totals']['center'])


if __name__=='__main__':
    run()
