"""Synchronized composite windows. Numbers larger than a JSON decimal reader are hexadecimal."""
from math import gcd,lcm,prod
from hashlib import sha256
from pathlib import Path
from collections import Counter
import json
from sieve import primes

HERE=Path(__file__).resolve().parent
X0=5359475398701874640320951
H=2*lcm(*range(1,48))*199*211


def centers():
    return [(e,c) for e in range(1,48) for c in range(1,e+1) if gcd(c,e)==1]


def rows(T):
    n=3*X0+11
    for e,c in centers():
        for v in range(c*n//e-T,c*n//e+T+1):
            t=e*v-c*n
            if abs(t)<=T*e and v%2:yield e,c,t


def put(x,M,y,p):
    return x+M*((y-x)*pow(M,-1,p)%p),M*p


def build(T):
    assert T>=32
    z=47*(T+14)
    small=primes(z)
    old=prod(p for p in small if p<=987)
    new=prod(p for p in small if p>987)
    x,M=put(X0,H*old,1,new)
    uncovered={}
    cnt=Counter()
    for e,c,t in rows(T):
        if t in (-11*c,7*c):
            cnt['arms_and_multiples']+=1
        elif gcd((c*(3*X0+11)+t)//e,old)>1:
            cnt['fixed']+=1
        elif gcd(14*c+t,new)>1:
            cnt['extended']+=1
        else:
            cnt['outside']+=1
            g=gcd(t,c)
            uncovered.setdefault((c//g,t//g),len(uncovered))
    limit=4*z
    while True:
        extra=[p for p in primes(limit) if p>2*z]
        if len(extra)>=len(uncovered)+4:break
        limit*=2
    for (c,t),i in uncovered.items():
        p=extra[i]
        x,M=put(x,M,(-11*c-t)*pow(3*c,-1,p),p)
    last=extra[len(uncovered):len(uncovered)+4]
    variants={}
    for mask in ['00','10','01']:
        y,Q=x,M
        for i,p in enumerate(last):
            arm=i//2
            y,Q=put(y,Q,-6*arm if mask[arm]=='0' else 1,p)
        delta=6 if mask=='01' else 0
        if mask!='00':assert gcd(y+delta,Q)==1
        variants[mask]=dict(X=hex(y),prime_shift=delta if mask!='00' else None)
    return dict(T=T,z=z,centers=len(centers()),odd_sites=sum(cnt.values()),counts=dict(cnt),
                aux=len(uncovered),last=last,modulus=hex(Q),bits=Q.bit_length(),classes=variants)


def verify(d):
    """Check all coordinates on the actual arithmetic progressions, without the construction rules."""
    T,z=d['T'],d['z']
    M=int(d['modulus'],16)
    S=prod(primes(z))
    assert z==47*(T+14) and M%(H*S)==0
    baseline=int(d['classes']['00']['X'],16)
    assert (baseline-X0)%H==0
    faces=centers()
    assert len(faces)==d['centers']==696
    extra=[p for p in primes(max(d['last'])) if p>2*z]
    assert extra[-4:]==d['last'] and len(extra)==d['aux']+4
    assert M%prod(extra)==0
    for mask,entry in d['classes'].items():
        y=int(entry['X'],16)
        n=3*y+11
        assert 0<y<M and n%6==2 and (y-baseline)%S==0 and (y-X0)%H==0
        assert n//47-T>max(extra)
        assert gcd(y*(y+6),S)==1
        if mask!='00':
            assert entry['prime_shift']==6*mask.index('1') and gcd(y+entry['prime_shift'],M)==1
        total=0
        used={}
        for e,c in faces:
            assert (y-baseline)%(2*e)==0 and (3*(y-baseline))%(e*S)==0
            # Reduce before dividing by e. All small-divisor tests see exactly these residues.
            b=c*(n%(2*e*S))
            start=-((e*T-b)//e)
            for v in range(start+(1-start%2), (b+e*T)//e+1, 2):
                total+=1
                t=e*v-b
                if (e,c)==(3,1) and t in (-11,7):
                    arm=(t+11)//18
                    if mask[arm]=='0':assert sum((y+6*arm)%p==0 for p in d['last'])>=2
                    continue
                if gcd(v,S)>1:continue
                g=gcd(t,c)
                w=extra[used.setdefault((c//g,t//g),len(used))]
                assert (c*n+t)%w==0
        assert total==d['odd_sites'] and len(used)==d['aux']
    assert len(d['classes'])==3


if __name__=='__main__':
    import sys
    d=build(32)
    verify(d)
    raw=json.dumps(d,separators=(',',':'))+'\n'
    path=HERE/'extension.json'
    if '--write' in sys.argv:path.write_text(raw)
    else:assert raw==path.read_text()
    print({k:v for k,v in d.items() if k not in ('modulus','classes')},sha256(raw.encode()).hexdigest()[:10])
