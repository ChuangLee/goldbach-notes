"""Choose centers from two public projections. Inspect the hidden table last."""
from collections import Counter
from hashlib import sha256
from random import Random
import numpy as np

from boxes import read,emit,table
import congruent


def specs():
    p=read('plan')['probe']
    for kind in ('design','heldout'):
        for b in p[kind]:
            for a in p['offsets']:
                x=(1<<b)+a
                shift=2*Random(x+931).randint(1,x//4)
                for u in (0,shift):
                    yield dict(x=x,k=p['k'],shift=u,part=kind)


def pack(a):
    return sha256(a.astype('<u4').tobytes()).hexdigest()


def public(spec,profiles=True):
    x,k,u=spec['x'],spec['k'],spec['shift']
    v=5*x//4
    m=x//2
    lower,_=table(x,k,m-1)
    Y=np.arange(m,v-1)
    take=np.ones(len(Y),dtype=bool)
    primes=[]
    for j in range(2,m):
        if j**k>x:
            break
        if lower[j]:
            take&=(Y-u)%j!=0
            primes.append(j)
    Y=Y[take]
    if (delta:=spec.get('lower',0)):
        lower=np.r_[np.zeros(delta,dtype=bool),lower[:-delta]]
    if not profiles:
        return Y,lower,primes
    return Y,lower,primes,profile(Y,lower)


def profile(Y,lower):
    x=2*len(lower)
    v=5*x//4
    X=np.flatnonzero(lower)
    def hist(a,d):
        return np.bincount(a%d,minlength=d).tolist()
    obs=dict(range=[x,v,2,0],minimum=32,
             profiles=[[d,hist(Y,d),hist(X,d)] for d in range(3,32)])
    return obs


def sample(lo,hi,d,a,n,seed):
    return Random(seed).sample(range(lo+(a-lo)%d,hi+1,d),n)


def select(obs,primes):
    guess=congruent.solve(obs)
    lo,hi,w,t=guess['range']
    n=obs['minimum']
    u=1
    for p in primes:
        if congruent.length(lo,hi,u*p,0)<n:
            break
        u*=p
    def draw(d,a):
        return sample(lo,hi,d,a,n,lo)
    r=(t+2*Random(lo+116).randint(1,max(1,w//2-1)))%w
    arms=dict(consecutive=list(range(lo,lo+2*n,2)),uniform=draw(2,0),
              **{'CRT-zero':draw(u,0)},learned=draw(w,t),scrambled=draw(w,r))
    return guess,arms


def measure(lower,Y,b,order):
    n=len(lower)
    # None of these comparisons uses an upper prime bit.
    first=np.full(len(Y),len(order),dtype=np.uint8)
    zero=None
    for i,s in enumerate(order):
        x=s-Y
        valid=(x>=2)&(x<n)
        hits=valid&lower[np.clip(x,0,n-1)]
        first[(first>i)&hits]=i
        if i==0:
            sites=Y[(Y>s//2)&~hits][:b]
            if len(sites)==b:
                zero=pack(sites)
    counts=np.bincount(first,minlength=len(order)+1)
    keys=list(map(str,order))
    cells=[['*',[keys[i]] if i<len(keys) else [],n] for i,n in enumerate(counts.tolist())]
    case=dict(classes={'*':b},order=keys,cells=cells)
    cert=congruent.certify(case)
    return case,dict(probes=order,paid=cert['first'] or len(order)+1,lower=cert['guaranteed'],
                     zero=zero,checked=len(order)*len(Y))


def truth(spec,Y):
    x=spec['x']
    upper=table(x,spec['k'],5*x//4)[0]
    P=np.flatnonzero(upper[x//2:-2])+x//2
    if not spec['shift']:
        return P
    return np.sort(np.random.default_rng(x+443).choice(Y,size=len(P),replace=False))


def run():
    results=[]
    stats={}
    for i,spec in enumerate(specs()):
        Y,lower,primes,obs=public(spec)
        prop,arms=select(obs,primes)
        # The panel is now immutable. Only after choosing, open the held table.
        hidden=truth(spec,Y)
        b=len(hidden)
        assert b and np.isin(hidden,Y).all()
        x=spec['x']
        rows={}
        side='shift' if spec['shift'] else 'prime'
        group=spec['part']+'-'+side
        metric=stats.setdefault(group,Counter())
        metric.update(cases=1,profiles=29*(len(Y)+int(lower.sum())),
                      scores=prop['cost']['scores'],trials=prop['cost']['trials'])
        for a,order in arms.items():
            case,obj=measure(lower,Y,b,order)
            if i in (0,1) and a=='learned':
                emit('projection-'+str(i),obs)
                emit('prefix-'+str(i),case)
            rows[a]=obj
            metric[a]+=obj['paid']
            metric['miss-'+a]+=int(obj['paid']==33)
            metric['no-zero']+=int(not obj['zero'])
            metric['access-'+a]+=min(32,obj['paid'])*len(Y)
        metric['better']+=int(rows['learned']['paid']<rows['uniform']['paid'])
        metric['worse']+=int(rows['learned']['paid']>rows['uniform']['paid'])
        results.append(dict(spec=spec,proposed=prop,answers=rows,hidden=pack(hidden),
                            eligible=len(Y),count=b,support=pack(Y)))
        print(i,group,x,prop['range'][2:],list(r['paid'] for r in rows.values()),flush=True)
    for k,c in stats.items():
        print(k,dict(c))
    emit('panels',dict(stats=stats,records=results))


if __name__=='__main__':
    run()
