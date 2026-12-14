"""Exact common X-step for an aligned divisor prefix and the frozen M59 signature."""
from math import gcd,lcm,prod
import json
from hashlib import sha256
from window import HERE,H,D,P,Z,X0,STOP,allowed,put,emit

L=lcm(*range(1,D+1))
MIN=lcm(H,L*prod(p for p in P if p<=D)//3)
BLOCK=prod(STOP)
assert H%199==H%211==0 and MIN==H*prod(p for p in P if p<=D)//6


def step(z):
    fixed=lcm(MIN,BLOCK,prod(p for p in P if p<=z))
    # Two distinct prime divisors above z must already belong to the common step.
    marked=sorted((p for p in STOP if p>z),reverse=True)[:2]
    missing=[p for p in P if p>z and fixed%p][:2-len(marked)]
    return fixed*prod(missing),marked+missing


def recipe(plan,z):
    Q,keys=step(z)
    assert len(keys)==2
    decisions={}
    for p in P:
        if Q%p or MIN%p==0 or p in keys:continue
        decisions[p]=plan[p] if p in plan else next(a for a in range(p) if allowed(p,a))
    y,M=X0%MIN,MIN
    for p,a in decisions.items():
        assert allowed(p,a)
        y,M=put(y,M,p,a)
    assert M*prod(keys)==Q and gcd(y*(y+6),M)==1
    classes={}
    for mask in ['00','10','01']:
        v,W=y,M
        for arm,p in enumerate(keys):
            a=(-6*arm if mask[arm]=='0' else 1)%p
            assert a not in STOP.get(p,())
            v,W=put(v,W,p,a)
        assert W==Q
        classes[mask]=hex(v)
    N=3*int(classes['00'],16)+11
    return dict(z=z,bits=Q.bit_length(),step=hex(Q),classes=classes,keys=keys,N00=hex(N),
                remaining00=hex(N//4-1-11139))


def produce():
    scan=json.loads((HERE/'scan.json').read_text())
    plan={p:a for p,a in scan['low']['plan'] if p<=563}
    strict=dict(scan['high']['plan'])
    strict.update((p,X0%p) for p in P if D<p<=987 and H%p)
    assert set(plan)<=STOP.keys()
    pieces=[]
    for z in range(D,Z+1):
        q,keys=step(z)
        if not pieces or pieces[-1][2:]!=[q.bit_length(),keys]:
            pieces.append([z,z,q.bit_length(),keys])
        else:pieces[-1][1]=z
    witness={str(z):recipe(plan,z) for z in (47,563,786,787,862,863,987,1551,1601,2162)}
    witness['old987']=recipe(strict,Z)
    digest=sha256()
    for lo,hi,bits,keys in pieces:
        r=recipe(plan,lo)
        assert r['bits']==bits and r['keys']==keys
        digest.update((json.dumps(r,sort_keys=True,separators=(',',':'))+'\n').encode())
    return dict(plan=sorted(plan.items()),strict=sorted(strict.items()),pieces=pieces,
                checksums=digest.hexdigest(),samples=witness)


if __name__=='__main__':
    data=produce()
    print(len(data['pieces']),[(k,v['bits'],v['keys']) for k,v in data['samples'].items()])
    emit('floor',data)
