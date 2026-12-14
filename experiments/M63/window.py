"""An address is an actual upper endpoint encoded by (e,c,t), e*v=c*N+t.
The fixed phase makes the entire address list independent of all later decisions.
"""
from functools import lru_cache
import hashlib
import json
from math import gcd,lcm,prod,isqrt
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'M59'
READ=json.loads((OLD/'period.json').read_text())
X0,H=int(READ['x']),int(READ['H'])
D,T=47,32
Z=D*(T+14)
FIRST=987
N0=3*X0+11
assert H==2*lcm(*range(1,D+1))*199*211


def primes(hi):
    return [p for p in range(2,hi+1) if all(p%q for q in range(2,isqrt(p)+1))]


P=primes(6000)
CONTROL=[5897,5903,5923,5927]
MENU=[p for p in P if 2*Z<p<CONTROL[0]]
assert len(MENU)==185
STOP={int(p):{(X0+H*j)%int(p) for j in rr} for p,rr in READ['classes'].items()}


def allowed(p,a):
    return a%p not in (0,p-6) and a%p not in STOP.get(p,())


def put(x,M,p,a):
    return x+((a-x)*pow(M,-1,p)%p)*M,M*p


def emit(name,data):
    raw=json.dumps(data,ensure_ascii=False,separators=(',',':'),sort_keys=True)+'\n'
    path=HERE/(name+'.json')
    if '--write' in sys.argv:path.write_text(raw)
    else:assert raw==path.read_text(),name
    print(name,len(raw),hashlib.sha256(raw.encode()).hexdigest()[:16],flush=True)


def addresses():
    for e in range(1,D+1):
        for c in range((e+1)//2,e+1):
            if gcd(c,e)!=1:continue
            u=c*N0//e
            for v in range(u-T,u+T+1):
                t=e*v-c*N0
                if v%2 and N0//2<v<=N0-3 and abs(t)<=e*T:yield e,c,t


ROWS=tuple(addresses())
assert len(ROWS)==11139


@lru_cache(None)
def initial(stop):
    # At the boundary, 25 has a proper factor, whereas 5 does not.
    Q=prod(p for p in P if p<=stop)
    out=[]
    for i,(e,c,t) in enumerate(ROWS):
        v=(c*N0+t)//e
        if gcd(v,Q*H)>1:continue
        w=N0-v
        if w<=T:
            if w not in P:continue
        elif gcd(w,Q*H)>1:continue
        out.append(i)
    return tuple(out)


@lru_cache(None)
def rules(p,frozen):
    assert p>D and H%p
    inv=[0]+[pow(3*c,-1,p) for c in range(1,D+1)]
    classes={}
    for i in initial(frozen):
        e,c,t=ROWS[i]
        for d,u in [(c,t),(e-c,-t)]:
            if not d:continue
            a=(-11*d-u)*inv[d]%p
            if allowed(p,a):classes[a]=classes.get(a,0)|(1<<i)
    return classes


def index(bits):
    while bits:
        low=bits&-bits
        yield low.bit_length()-1
        bits-=low


def full(frozen):
    return sum(1<<i for i in initial(frozen))


def first_class(p,frozen,todo):
    # The last default is also used for primes after the cover is complete.
    best=min(((-(m&todo).bit_count(),a) for a,m in rules(p,frozen).items()),default=(0,0)) if todo else (0,0)
    if not best[0]:return next(a for a in range(p) if allowed(p,a))
    return best[1]


def solve(frozen,z,b=None):
    assert frozen>=D and z>=FIRST and frozen<=z
    start=full(frozen)
    left=start
    plan=[]
    last=frozen
    for p in P:
        if p<=frozen or p>z or H%p==0:continue
        a=b%p if b is not None else first_class(p,frozen,left)
        assert allowed(p,a)
        m=rules(p,frozen).get(a,0) if left else 0
        if m&left:last=p
        left&=~m
        plan.append((p,a))
    unpaid=left.bit_count()
    pool={p:rules(p,frozen) for p in MENU} if left else {}
    new=[]
    while left:
        gain,p,a=min((-(m&left).bit_count(),p,a) for p,opts in pool.items() for a,m in opts.items() if m&left)
        left&=~pool.pop(p)[a]
        new.append((p,a))
    return build(frozen,z,plan,new,dict(b=b,start=start.bit_count(),last=last,unpaid=unpaid))


def build(frozen,z,plan,new,stats,controls=CONTROL):
    x=X0
    M=H*prod(p for p in P if p<=frozen or (p<=z and H%p==0))
    x%=M
    for p,a in plan+new:
        assert allowed(p,a)
        x,M=put(x,M,p,a)
    assert gcd(M,x*(x+6))==1
    classes={}
    for mask in ['00','10','01']:
        y,Q=x,M
        for i,p in enumerate(controls):
            arm=i//2
            y,Q=put(y,Q,p,-6*arm if mask[arm]=='0' else 1)
        classes[mask]=hex(y)
    N=3*int(classes['00'],16)+11
    return dict(frozen=frozen,z=z,stats=stats,plan=plan,new=new,controls=controls,
                fresh=len(new),bits=Q.bit_length(),classes=classes,modulus=hex(Q),
                N00=hex(N),remaining00=hex(N//4-1-len(ROWS)))


def scan():
    all_results={}
    for b in (-8,-7,-5,-4,-3,-2,-1,1,2):
        n=3*b+11
        all_results[str(n)]=solve(FIRST,D*(T+abs(n)),b)
    all_results['high']=solve(FIRST,Z)
    all_results['low']=solve(D,FIRST)
    return all_results


if __name__=='__main__':
    data=scan()
    for k,row in data.items():print(k,row['z'],row['stats'],row['fresh'],row['bits'])
    emit('scan',data)
