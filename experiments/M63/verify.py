"""Independent check from the actual integers, with a second period calculation.
Only M59's independent physical checker is shared. Does not import window.py or floor.py.
"""
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from math import gcd,lcm,isqrt,prod
from pathlib import Path
import json
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'M59'))
import check as old

def read(name):return json.loads((HERE/(name+'.json')).read_text())

base=old.read('period')
X,H=int(base['x']),int(base['H'])
PR=[i for i in range(2,6001) if old.trial(i)]
FORBID={int(p):set(js) for p,js in base['classes'].items()}
L=lcm(*range(1,48))
MOD=prod(FORBID)*H


@lru_cache(None)
def primeprod(z):return prod(p for p in PR if p<=z)


def required(z):
    # For every e and p, 3*step/e must be a multiple of p.
    Q=lcm(MOD,*(e*primeprod(z)//gcd(3,e*primeprod(z)) for e in range(1,48)))
    known=[p for p in PR if p>z and Q%p==0]
    free=[p for p in PR if p>z and Q%p!=0][:2]
    # Enumerate possible prices. All unlisted primes are more expensive.
    return min(lcm(Q,a,b) for a,b in combinations(known+free,2))


def physical(x,M,rad=32):
    n=3*x+11
    assert n%4==0 and n>4*rad*47**2 and n//47-rad>6000
    pairs=set()
    for e in range(1,48):
        for c in range(1,e+1):
            if gcd(c,e)>1:continue
            u=n*c//e
            for v in range(u-rad,u+rad+1):
                if not 1<v<n-1 or v%2==0 or abs(e*v-c*n)>e*rad:continue
                pairs.add(min(v,n-v))
    for p in pairs:
        q=n-p
        a=gcd(q,M)
        if 1<a<q:continue
        a=gcd(p,M)
        if 1<a<p:continue
        # A small complementary prime is never charged. 25, for instance, has factor 5.
        assert p<=rad and any(p%f==0 for f in range(2,isqrt(p)+1)),(n,p)
    return len(pairs)


def check_one(r,scan=False,strict=False,fast=False):
    Q=int(r['modulus' if scan else 'step'],16)
    z=r['z']
    assert Q.bit_length()==r['bits'] and 3*Q%(L*primeprod(z))==0 and Q%MOD==0
    y=int(r['classes']['00'],16)
    assert 3*y+11==int(r['N00'],16)
    assert (3*y+11)//4-1-11139==int(r['remaining00'],16)
    if not scan:assert Q==required(z)
    else:
        freeze=r['frozen']
        factors=[p for p,a in r['plan']+r['new']]
        assert len(set(factors))==len(factors) and all(p in PR for p in factors)
        assert Q==H*prod(p for p in PR if p<=z)*prod(p for p,a in r['new'])*prod(r['controls'])
        assert all(y%p==a for p,a in r['plan']+r['new'])
        if r['stats']['b'] is not None:
            b=r['stats']['b']
            assert all(y%p==b%p for p in PR if freeze<p<=z)
        assert 3*(y-X)%(L*primeprod(freeze))==0
    if strict:assert 3*(y-X)%(L*primeprod(987))==0
    assert set(r['classes'])=={'00','10','01'}
    for mask,v in r['classes'].items():
        x=int(v,16)
        assert 0<x<Q and (x-X)%H==0 and 3*(x-y)%(L*primeprod(z))==0
        assert gcd(primeprod(z),x*(x+6))==1
        assert all(((x-X)//H)%p not in js for p,js in FORBID.items())
        for i,bit in enumerate(mask):
            h=gcd(x+6*i,Q)
            if bit=='1':assert h==1
            else:assert 1<h<x+6*i
        if not fast:
            assert old.physical(3*x+11,x,47)==base['signature']
            assert physical(x,Q)==11139


def crt(items):
    M=prod(r for r,a in items)
    return sum(a*(M//r)*pow(M//r,-1,r) for r,a in items)%M


def reconstruct(plan,z,keys):
    Q=required(z)
    # Force exact alignment at 47, expressed as the constraints on X, not on j.
    A=lcm(H,*(e*primeprod(47)//3 for e in range(1,48)))
    assert A==H*primeprod(47)//6
    terms=[(A,X)]
    for p in PR:
        if A%p and Q%p==0 and p not in keys:
            a=plan.get(p)
            if a is None:
                a=next(v for v in range(1,p) if v!=p-6 and
                       ((v-X)*pow(H,-1,p))%p not in FORBID.get(p,()))
            terms.append((p,a))
    assert prod(q for q,a in terms)*prod(keys)==Q
    variants={}
    for mask in ['00','10','01']:
        rest=[(p,1 if mask[i]=='1' else -6*i) for i,p in enumerate(keys)]
        variants[mask]=hex(crt(terms+rest))
    n=3*int(variants['00'],16)+11
    return dict(z=z,bits=Q.bit_length(),step=hex(Q),classes=variants,keys=keys,
                N00=hex(n),remaining00=hex(n//4-1-11139))


def verify_floor():
    data=read('floor')
    samples=data['samples']
    for k,r in samples.items():
        check_one(r,strict=k=='old987')
    # One common set of prime divisors through 563 certifies the entire family.
    plan=dict(data['plan'])
    assert sorted(plan)==[p for p in PR if 47<p<=563 and H%p]
    A=H*primeprod(47)//6
    core=crt([(A,X),*plan.items()])
    W=A*prod(plan)
    assert physical(core,W)==11139
    start=47
    digest=sha256()
    for lo,hi,bits,keys in data['pieces']:
        assert lo==start and lo<=hi and min(keys)>hi
        r=reconstruct(plan,lo,keys)
        assert r['bits']==bits
        check_one(r,fast=True)
        for v in r['classes'].values():assert (int(v,16)-core)%W==0
        Q=int(r['step'],16)
        assert all(required(z)==Q for z in range(lo,hi+1))
        digest.update((json.dumps(r,sort_keys=True,separators=(',',':'))+'\n').encode())
        start=hi+1
    assert start==2163 and digest.hexdigest()==data['checksums']
    for name,r in samples.items():
        assert reconstruct(dict(data['strict']) if name=='old987' else plan,r['z'],r['keys'])==r
    return len(data['pieces'])


def verify_reserve():
    d=read('reserve')
    r=d['certificate']
    check_one(r,strict=True)
    starts=set()
    for e in range(1,48):
        for c in range(1,e+1):
            if gcd(c,e)>1:continue
            n=3*X+11
            for v in range(c*n//e-32,c*n//e+33):
                if v%2==0 or abs(e*v-c*n)>32*e or not n//2<v<=n-3:continue
                if gcd(v,primeprod(987))>1:continue
                if (e>1 and gcd(n-v,primeprod(987))>1) or (e==1 and not old.trial(n-v)):continue
                starts.add((e,c,e*v-c*n))
    assert len(starts)==193
    active={p for p in PR if 987<p<=2162}
    def hits(e,c,t,p,a):
        return ((c*(3*a+11)+t)%p==0 or (e>1 and ((e-c)*(3*a+11)-t)%p==0))
    oldhits={p:{s for s in starts if hits(*s,p,1)} for p in active}
    free={p for p in active if p>1081 and not oldhits[p]}
    assert sorted(free)==d['idle']
    unpaid=starts-set().union(*oldhits.values())
    assert len(starts)-len(unpaid)==d['old']
    x=int(r['classes']['00'],16)
    used=set()
    for p,a,rows in d['picks']:
        assert p in free-used and x%p==a
        used.add(p)
        actual={s for s in unpaid if hits(*s,p,a)}
        assert actual==set(map(tuple,rows)) and actual
        unpaid-=actual
    assert not unpaid and all(x%p==1 for p in active-used)


def verify_words():
    d=read('words')
    R=[p for p in PR if 2<p<=32]
    assert R==d['rows'] and [0]+[r for r in R if r!=11]==d['letters']
    for name in ['plan','strict']:
        ring=d[name]
        r=ring['sample']
        check_one(r,strict=name=='strict')
        cut=ring['cut']
        cols=[p for p in PR if cut<p<=2162]
        assert cols==ring['columns'] and len(cols)==len(ring['residues'])
        assert int(ring['words'])==10**len(cols)
        n=int(r['N00'],16)
        least=[next(p for p in PR if (n-t)%p==0) for t in R]
        assert ring['least']==least and max(least)<=cut
        core=int(r['step'],16)//prod(cols+r['keys'])
        assert physical((n-11)//3,core)==11139
        for j,(p,options) in enumerate(zip(cols,ring['residues'])):
            assert len(set(options))==len(options)==10
            for digit,a in enumerate(options):
                assert 0<=a<p and (a*(a+6))%p
                assert ((a-X)*pow(H,-1,p))%p not in FORBID.get(p,())
                hit=[t for t in R if (3*a+11)%p==t]
                assert hit==([d['letters'][digit]] if digit else [])
            assert (n-11)//3%p==options[int(ring['cycle'][j])]
    masks=d['masks']
    x,Q=int(masks['X'],16),int(masks['step'],16)
    shifts=list(map(lambda s:int(s,16),masks['increments']))
    assert Q==required(2162) and len(shifts)==9
    digest=sha256()
    seen=set()
    for k in range(512):
        y=(x+sum(inc for j,inc in enumerate(shifts) if k>>j&1))%Q
        n=3*y+11
        assert (y-(int(r['N00'],16)-11)//3)%core==0
        assert gcd(y*(y+6),primeprod(2162))==1
        assert all((y+6*i)%p==0 for i,p in enumerate(r['keys']))
        for j,p in enumerate(cols):
            digit=j+1 if j<9 and k>>j&1 else 0
            assert y%p==ring['residues'][j][digit]
        assert n//47-32>6000 and all(1<gcd(y+b,Q)<y+b for b in (0,6))
        assert old.physical(n,y,47)==base['signature']
        assert [next(p for p in PR if (n-t)%p==0) for t in R]==least
        got=tuple(t for t in R if any((n-t)%p==0 for p in cols))
        assert got==tuple(t for j,t in enumerate(d['letters'][1:]) if k>>j&1)
        seen.add(got)
        digest.update((hex(n)+'\n').encode())
    assert len(seen)==masks['count']==512 and digest.hexdigest()==masks['sha256']


def verify_boundary():
    d=read('boundary')
    r=d['blank']
    check_one(r)
    Q=int(r['step'],16)
    x=int(r['classes']['00'],16)
    n=3*x+11
    small=[p for p in PR if 2<p<=32]
    letters=[t for t in small if t!=11]
    pool=[p for p in PR if 563<p<=2162]
    work,free=pool[:-9],pool[-9:]
    assert work==d['columns'] and free==d['free']
    core=Q//prod(pool+r['keys'])
    frozen=int(read('words')['plan']['sample']['classes']['00'],16)
    assert (x-frozen)%core==0 and physical(x,core)==11139
    assert [n%p for p in work]==d['plan'] and all(n%p not in small for p in work)
    assert all(n%p==14 for p in free)
    assert r['keys']==[2179,2203] and x%2179==(x+6)%2203==0
    # The entire product of the ten-symbol alphabets can be written on these nine columns.
    for p in free:
        assert p not in FORBID
        for t in [14]+letters:
            assert ((t-11)*(t+7))%p!=0
    assert len(set(letters+[14]))==10
    lower=core*prod(work)
    R=[i for i in range(2,d['dual']['stop']+1) if old.trial(i)]
    factors=d['factors']
    assert len(factors)==d['count'] and R[len(factors)-1:len(factors)+1]==[d['last'],d['first']]
    assert d['first']>d['target'] and gcd(n-d['first'],primeprod(2162))==1
    assert sum(gcd(n-a,core)==1 for a in R[:len(factors)])==d['left_before']
    for a,f in zip(R,factors):
        assert f in PR and f<=2162 and lower%f==0 and (n-a)%f==0 and f<n-a
        assert all((n-a)%p for p in PR if p<f and lower%p==0)
    digest=sha256()
    shifts=list(map(lambda s:int(s,16),d['increments']))
    assert len(shifts)==9
    seen=set()
    for k in range(512):
        y=(x+sum(inc for j,inc in enumerate(shifts) if k>>j&1))%Q
        N=3*y+11
        assert N>max(R)+2162 and N//47-32>max(R) and (y-x)%(lower*prod(r['keys']))==0
        assert all(N%p==(letters[j] if k>>j&1 else 14) for j,p in enumerate(free))
        assert all((N-a)%f==0 for a,f in zip(R,factors))
        assert old.physical(N,y,47)==base['signature']
        seen.add(N)
        digest.update((hex(N)+'\n').encode())
    assert len(seen)==512 and d['sha256']==digest.hexdigest()
    # Independent cut. Enumerate X residues, including the empty groups.
    cert=d['dual']
    todo=[a for a in R if gcd(n-a,core)==1]
    assert len(todo)==len(cert['weights'])==cert['rows'] and todo[-1]==cert['last']
    assert all(type(v) is int and v>=0 for v in cert['weights'])
    price=plain=0
    for p in work:
        counts=[0]*p
        weight=[0]*p
        for a,v in zip(todo,cert['weights']):
            counts[a%p]+=1
            weight[a%p]+=v
        permit=[(3*b+11)%p for b in range(1,p) if b!=p-6 and (3*b+11)%p not in small
                and ((b-X)*pow(H,-1,p))%p not in FORBID.get(p,())]
        price+=max(weight[a] for a in permit)
        plain+=max(counts[a] for a in permit)
    assert plain==cert['plain']>=len(todo)
    assert price==cert['capacity']<cert['total']==sum(cert['weights'])
    return d['last'],cert['last'],sum(cert['weights'])-price


if __name__=='__main__':
    if not __debug__:raise RuntimeError('checks require Python without -O')
    old.verify_period()
    if '--floor' not in sys.argv:
        for k,r in read('scan').items():check_one(r,True)
        print('11 baseline and alternative constructions verified',flush=True)
    print('physical pairs, period minima and all 2116 thresholds verified in',verify_floor(),'pieces')
    verify_reserve()
    verify_words()
    print('simultaneous release, both alphabets and all 512 masks verified')
    print('boundary, obstruction and weighted deficit',verify_boundary())
