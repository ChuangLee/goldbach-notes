"""Protect the two chosen sites while charging just one end per pair.
Reconstruct all large witnesses from the recipe. No decimal conversion of huge integers.
"""
from functools import lru_cache
from hashlib import sha256
from math import gcd,lcm,prod
from pathlib import Path
import json
import sys
from extend import X0,H,put
from sieve import primes

S=prod(primes(987))


def large_part(n):
    while (g:=gcd(n,S))>1:n//=g
    return n


def prefix(D,T):
    z=D*(T+14)
    R=prod(p for p in primes(z) if p>987)
    L=lcm(*range(1,D+1))
    b=large_part(L)
    A=lcm(L//b,H)*S
    x,M=put(X0%A,A,1,b*R)
    assert (x-X0)%H==0 and M%(L*S*R)==0
    return z,x,M,R


@lru_cache(None)
def smooth(n):
    return n!=0 and large_part(abs(n))==1


def inspect(n,e,c,T,R):
    """Enumerate physical upper endpoints by their offsets. Handle the edge separately."""
    b=large_part(e)
    a=n%(e*S)
    counts=[0,0]
    unpaid=[]
    start=1 if 2*c==e else -e*T
    end=-3 if e==1 else e*T
    for t in range(start+((e-c*a-start)%(2*e)),end+1,2*e):
        counts[0]+=1
        left,right=14*c+t,14*(e-c)-t
        assert left%b==0 and right%b==0 and (c*a+t)%e==0
        if gcd((c*a+t)//e,S)>1 or gcd(left//b,R)>1:continue
        if e!=1:
            if gcd(((e-c)*a-t)//e,S)>1 or gcd(right//b,R)>1:continue
            assert smooth(left//b) and smooth(right//b)
            counts[1]+=1
        # A small complementary prime is never charged as a composite.
        assert t not in (-11*c,7*c)
        unpaid.append(t)
    return counts[0],counts[1],unpaid


def centers(D):
    for e in range(1,D+1):
        for c in range((e+1)//2,e+1):
            if gcd(c,e)==1:yield e,c


def ratio(c,t):
    g=gcd(c,t)
    return c//g,t//g


def construct(D,T,save=False):
    z,x,M,R=prefix(D,T)
    n=3*x+11
    assert n>4*T*D*D and n%4==0
    total=interior=edge=0
    units=set()
    jobs={}
    for e,c in centers(D):
        count,inside,unpaid=inspect(n,e,c,T,R)
        total+=count
        interior+=inside
        if e==1:edge=len(unpaid)
        for t in unpaid:
            jobs.setdefault(ratio(c,t),len(jobs))
            if e>1:units.add(ratio(14*e,14*c+t))
    limit=4*z
    while True:
        extra=[p for p in primes(limit) if p>2*z][:len(jobs)+4]
        if len(extra)==len(jobs)+4:break
        limit*=2
    before=M.bit_length()
    if not save:M*=prod(extra[:-4])
    else:
        for (c,t),i in jobs.items():
            p=extra[i]
            x,M=put(x,M,(-11*c-t)*pow(3*c,-1,p),p)
    Q=M*prod(extra[-4:])
    out=dict(D=D,T=T,z=z,centers=2*sum(1 for _ in centers(D))-2,covered_pairs=total,
             interior_unpaid=interior,edge_unpaid=edge,distinct_unit_values=len(units),
             fresh=len(jobs),last=extra[-4:],prefix_bits=before,bits=Q.bit_length())
    if not save:return out
    variants={}
    for mask in ['00','10','01']:
        y,W=x,M
        for i,p in enumerate(extra[-4:]):
            y,W=put(y,W,-6*(i//2) if mask[i//2]=='0' else 1,p)
        assert W==Q
        for i,bit in enumerate(mask):
            g=gcd(y+6*i,Q)
            if bit=='1':assert g==1
            else:assert g%prod(extra[-4+2*i:][:2])==0
        variants[mask]=hex(y)
    N=3*int(variants['00'],16)+11
    out.update(classes=variants,modulus=hex(Q),N00=hex(N),remaining00=hex(N//4-1-total))
    return out


def verify(d):
    """Independently enumerate physical integers. Do not rely on the S-unit filter or its grouping."""
    D,T=d['D'],d['T']
    M=int(d['modulus'],16)
    Sfull=prod(primes(d['z']))
    A=lcm(*range(1,D+1))*Sfull
    assert M%A==0 and M%H==0 and len(d['classes'])==3
    for mask,X in d['classes'].items():
        y=int(X,16)
        n=3*y+11
        assert 0<y<M and n%4==0 and (y-X0)%H==0 and (y-X0)%(S*H)==0
        assert n>4*T*D**2 and n//D-T>max(d['last'])
        assert (n-int(d['N00'],16))%(2*A)==0
        for i,bit in enumerate(mask):
            h=gcd(y+6*i,M)
            assert gcd(y+6*i,Sfull)==1
            if bit=='1':assert h==1
            else:assert sum(h%p==0 for p in d['last'])==2
        seen=set()
        for e in range(1,D+1):
            for c in range(1,e+1):
                if gcd(c,e)>1:continue
                center=c*n//e
                for v in range(center-T,center+T+1):
                    if v%2==0 or not 1<v<n-1 or abs(e*v-c*n)>e*T:continue
                    p=min(v,n-v)
                    if p in seen:continue
                    seen.add(p)
                    u=n-p
                    h=gcd(u,M)
                    if 1<h<u:continue
                    h=gcd(p,M)
                    if h==p and p<=T and any(1<r<p and p%r==0 for r in primes(T)):continue
                    assert 1<h<p
        assert len(seen)==d['covered_pairs']
        if mask=='00':
            assert n==int(d['N00'],16)
            assert n//4-1-len(seen)==int(d['remaining00'],16)


def boundary():
    # 991 crosses the frozen set. Exercise the denominator cancellation at 991 and 2*991.
    D,T=1982,32
    z,x,M,R=prefix(D,T)
    N=3*x+11
    out=[]
    for e,c in [(991,496),(991,497),(1982,993),(1982,997)]:
        assert large_part(e)==991 and M%(991**2)==0
        count,inside,ts=inspect(N,e,c,T,R)
        h=0
        for v in range(c*N//e-T,c*N//e+T+1):
            if v%2==0 or abs(e*v-c*N)>e*T:continue
            h+=1
            assert ((e*v-c*N) in ts)==(gcd(v*(N-v),S*R)==1)
        assert h==count
        out.append([e,c,count,inside])
    assert {bool(row[-1]) for row in out}=={False,True}
    return out


if __name__=='__main__':
    if not __debug__:raise RuntimeError('use Python without -O')
    sample=construct(47,32,True)
    verify(sample)
    series=[construct(d,t) for d,t in [(47,32),(47,64),(64,64),(96,96)]]
    assert all(sample[k]==v for k,v in series[0].items())
    d=dict(sample=sample,prices=series,denominator_checks=boundary())
    raw=json.dumps(d,separators=(',',':'))+'\n'
    path=Path(__file__).with_suffix('.json')
    if '--write' in sys.argv:path.write_text(raw)
    else:assert raw==path.read_text()
    print(series,d['denominator_checks'],sha256(raw.encode()).hexdigest()[:10])
