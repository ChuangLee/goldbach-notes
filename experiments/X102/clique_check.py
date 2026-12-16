#!/usr/bin/env python3
"""Exact local clique costs and signed-permutation witnesses for CLIQUE.md."""
import json, math, itertools
from fractions import Fraction
from decimal import Decimal, localcontext
from functools import lru_cache

def sigma(m):
    assert m%2==0 and m%3
    return (1 if m%3==1 else -1)

def trial(n):
    if n<2 or n%2==0:return n==2
    return all(n%d for d in range(3,math.isqrt(n)+1,2))

def cost(d):
    r=len(d)
    if r%2:return Fraction(sum(d),r)
    return Fraction(sum((r*(a+b)-2*sum(d))**2 for a,b in zip(d[::2],d[1::2])),2*r*r)

@lru_cache(None)
def primes(r):
    return tuple(q for q in range(2,r*r+1) if trial(q))

def allowed(p,x,d,h):
    vals=[(x-di)%p for di in d]
    return all(vals) and all((a*b+h)%p for a,b in itertools.combinations(vals,2))

def local(d,m):
    res={}
    for p in primes(len(d)):
        x=next((x for x in range(1,p) if allowed(p,x,d,m*sigma(m))),None)
        if x is None:return None
        res[p]=x
    return res

def minimize(r,m):
    # Get the first admissible packet by ascending diameter.
    for k in itertools.count(r-1):
        d0=next((d for inner in itertools.combinations(range(6,k*6,6),r-2)
                 for d in [(0,)+inner+(6*k,)] if local(d,m)),None)
        if d0 is not None:break
    c=cost(d0)
    limit=int(r*c) if r%2 else math.isqrt(int(4*c))
    winners=[];cnt=0;examined=0
    for tail in itertools.combinations(range(6,limit+1,6),r-1):
        d=(0,)+tail; cnt+=1
        val=cost(d)
        if val>c:continue
        examined+=1
        a=local(d,m)
        if a is None:continue
        if val<c:c=val;winners=[]
        winners.append(dict(d=d,residues=a))
    assert cnt==math.comb(limit//6,r-1) and winners
    return dict(r=r,m=m,sigma=sigma(m),seed=d0,diameter_bound=limit,packets=cnt,
                tested_local=examined,minimum=str(c),winners=winners)


def verified_primes(cert):
    # Complete p-1 factorizations and elements of order p-1.
    good={2}
    for p in sorted(map(int,cert)):
        a,fac=cert[str(p)]
        assert all(q in good and e>0 for q,e in fac)
        assert math.prod(q**e for q,e in fac)==p-1
        assert pow(a,p-1,p)==1 and all(math.gcd(pow(a,(p-1)//q,p)-1,p)==1 for q,e in fac)
        good.add(p)
    return good

def witness(item,good,opt):
    t,m,d=item['t'],item['m'],item['d']
    r=len(d);s=r//2
    p=[t-di for di in d]
    labels=dict(item['labels']); allq=set()
    h=m*sigma(m)
    assert local(d,m) and t>max(d)+r*r
    for mask in range(1,1<<r):
        ps=[a for j,a in enumerate(p) if mask>>j&1]
        a=math.prod(ps)
        qs=labels[mask]
        assert len(qs)==math.factorial(len(ps)-1)
        for q in qs:
            assert q in good and q not in allq
            allq.add(q)
            if len(ps)==1:assert q==a
            if len(ps)==2:assert q==a+h and (a-h)%3==0
            if len(ps)>=3:assert (q-a)%h==0 and (q-a)//h>0

    def partitions(mask):
        if not mask:
            yield ()
            return
        sub=mask
        while sub:
            if sub&(mask&-mask):
                for tail in partitions(mask^sub):
                    for q in labels[sub]:yield (q,)+tail
            sub=(sub-1)&mask

    rows={}; marks={}
    for qs in partitions((1<<r)-1):
        n=math.prod(qs)
        assert n not in rows and len(set(qs))==len(qs)
        w=(-1)**(len(qs)+1)
        rows[n]=(w,qs)
        ds=[1]
        for a in qs:ds+=[a*d for d in ds]
        for z in ds:marks[z]=marks.get(z,0)+w
    L,U=min(rows),max(rows);width=U-L
    first=min(z for z,v in marks.items() if v)
    target=sum(w for w,qs in rows.values() if len(qs)==1)
    assert first**(r-1)>U**(r-2) # X=U, theta=(r-2)/(r-1)
    assert len(rows)==math.factorial(r) and target==math.factorial(r-1)
    assert L*2>U and len({n%m for n in rows})==1
    assert math.gcd(L,m)==1
    n0=math.prod(p); ps=p[r%2:]
    other=(p[0] if r%2 else 1)*math.prod(a*b+h for a,b in zip(ps[::2],ps[1::2]))
    assert {n0,other}=={L,U}
    if r==4:
        assert width==m*(p[0]*p[1]+p[2]*p[3]+h)
    with localcontext() as ctx:
        ctx.prec=75
        R=Decimal(L)**(Decimal(1)/r)
        Phi=Decimal(L)*((1+m/(R*R))**s-1)
        coeff=(width-Phi)/(m*R**(r-3-int(r%2==0)))
        assert coeff>0
    return dict(r=r,m=m,t=t,d=d,packet_cost=str(cost(d)),optimal=cost(d)==opt[(r,m)],
                L=L,U=U,width=width,scaled_excess=format(coeff,'.12f'),delta_prime=target,
                min_nonzero_marker=first,checked_divisors=len(marks),
                rows=[[n,w,list(qs)] for n,(w,qs) in sorted(rows.items())])

def check_matchings(r):
    # Enumerate all perfect or near-perfect matchings including the odd omission.
    def perfect(x):
        if not x:
            yield ()
            return
        for j in range(1,len(x)):
            for rest in perfect(x[1:j]+x[j+1:]):
                yield ((x[0],x[j]),)+rest
    x=tuple(range(r))
    ms=list(perfect(x)) if r%2==0 else [m for i in x for m in perfect(x[:i]+x[i+1:])]
    counts=[]
    for k in range(r//2+1):
        same=sorted({sum((a<k)==(b<k) for a,b in m) for m in ms})
        assert (len(same)==1)==(k==0 or (k==1 and not r%2))
        counts.append(same)
    return dict(r=r,matchings=len(ms),same_counts_by_minority=counts)

if __name__=='__main__':
    from pathlib import Path
    given=json.loads(Path(__file__).with_name('clique_primes.json').read_text())
    good=verified_primes(given['cert'])
    costs=[minimize(r,m) for r in (3,4,5,6) for m in ((2,4,8,10,14) if r<6 else (2,10))]
    opt={(u['r'],u['m']):Fraction(u['minimum']) for u in costs}
    ex=[witness(t,good,opt) for t in given['examples']]
    assert [opt[r,2] for r in range(3,7)]==[12,900,Fraction(144,5),11100]
    assert local((0,6,12),2) is None and not any(allowed(5,x,(0,6,12),-2) for x in range(5))
    assert all((a*b+1)%2==0 for a,b in itertools.product((1,3,5),repeat=2))
    assert [v['optimal'] for v in ex]==[True,True,False,True,True]
    print(json.dumps(dict(local_costs=costs,certified_primes=len(good),examples=ex,
          controls=dict(bad_packet_mod_5=[0,6,12],odd_step_one_even=True),
          matching_counts=[check_matchings(r) for r in range(3,11)]),indent=2))
