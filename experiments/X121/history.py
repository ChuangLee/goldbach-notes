"""Test a proposed history of irreversible erasures.
One data pair j uses cards 2j,2j+1. Controls use a disjoint final interval.
A row is a set of positive integer factors (card names are zero based).
This demonstration looks at small relations only, with no external packages.
"""
from collections import Counter
from itertools import combinations,permutations,product
from math import prod,isqrt,factorial
from pathlib import Path
from fractions import Fraction as Q
import json,sys

HERE=Path(__file__).resolve().parent


def branches(first,last,base,path=()):
    """Leaf indices [first,last); controls sorted by their in-order position."""
    if last-first==1:
        yield path
        return
    mid=(first+last)//2
    bit=1<<(base+mid-1)
    yield from branches(first,mid,base,path+((bit,False),))
    yield from branches(mid,last,base,path+((bit,True),))


def compile_rows(supports,signs):
    b=1+max(max(s) for s in supports)
    assert all(s and len(s)==len(set(s)) and min(s)>=0 for s in supports)
    assert len(signs)==len(supports) and all(z in (0,1) for z in signs)
    found=Counter()
    paths=list(branches(0,len(supports),2*b))
    for s,parity,path in zip(supports,signs,paths):
        terms=[(0,parity)]
        for bit,opened in path:
            # Left reads x, right reads (1-x).
            terms=[(t|bit,a^opened) for t,a in terms]+(terms if opened else [])
        for j in s:
            terms=[(t | (1<<(2*j+sbit)),a^sbit) for t,a in terms for sbit in range(2)]
        for t,a in terms:
            if not a:
                found[t]+=1
    return b,found


def survive(table,opened):
    return sum(v for row,v in table.items() if not row&opened)


def least(supports,signs):
    for size in range(1,len(signs)+1):
        for ids in combinations(range(len(signs)),size):
            deg=Counter(j for i in ids for j in supports[i])
            if all(c%2==0 for c in deg.values()) and sum(signs[i] for i in ids)%2:
                return list(ids)
    return None


def ring(k):
    return dict(name="cycle-"+str(k),supports=[[i,(i+1)%k] for i in range(k)],switch=[1]+[0]*(k-1))


def structured(task):
    s,h=task['supports'],task['switch']
    b,x=compile_rows(s,[0]*len(s))
    _,y=compile_rows(s,h)
    n=2*b+len(s)-1
    witness=least(s,h)
    assert sum(x.values())==sum(y.values())
    if min(map(len,s))>=2:
        assert all(survive(x,1<<i)==survive(y,1<<i) for i in range(n))
    def sample(table):
        obs=Counter()
        for bits in product((0,1),repeat=b):
            active=sum(1<<(2*i+r) for i,r in enumerate(bits))
            rows=[]
            for j in range(len(s)):
                rows.append(survive(table,active))
                active|=1<<(2*b+j)
            assert rows==sorted(rows,reverse=True)
            obs[tuple(rows)]+=1
        return obs
    p,q=map(sample,(x,y))
    good=[]
    for mask in range(1<<len(s)):
        ids=[i for i in range(len(s)) if mask>>i&1]
        def project(dist):
            out=Counter()
            for row,c in dist.items():
                out[tuple(row[i] for i in ids)]+=c
            return out
        a,c=project(p),project(q)
        hit=least([s[i] for i in ids],[h[i] for i in ids]) is not None
        assert (not (a&c)) if hit else a==c
        if hit and not any(set(t)<=set(ids) for t in good):
            good.append(ids)
    return dict(test=task['name'],cards=n,candidates=sum(x.values()),
                max_hits=max(row.bit_count() for row in set(x)|set(y)),trigger=witness,
                checked_families=2**len(s),minimal=good,
                support_sizes=[len(p),len(q)],first=[min(p),min(q)],
                separate_fresh_resets=any(len(i)==1 for i in good))


def real(plan):
    q=plan['cards']
    task=ring(3)
    b=3
    s=task["supports"]
    cards=len(q)
    tables=[compile_rows(s,h)[1] for h in ([0,0,0],task['switch'])]
    M=prod(q)
    n=M*plan['multiplier']+1
    assert n%2==0 and cards==2*b+2
    def prime(p):
        return p>1 and (p==2 or (p%2==1 and all(p%i for i in range(3,isqrt(p)+1,2))))
    assert all(map(prime,q)) and len(set(q))==len(q)
    pool={}
    for mask,qty in sorted((tables[0]|tables[1]).items()):
        residue=sum((2-(mask>>i&1))*(M//r)*pow(M//r,-1,r) for i,r in enumerate(q))%M
        xs=[]
        for t in range(plan['multiplier']):
            p=t*M+residue
            if n<3*p and 2*p<n and prime(p):
                assert sum(1<<j for j,r in enumerate(q) if (n-p)%r==0)==mask
                assert mask.bit_count()>=2
                xs.append(p)
                if len(xs)==qty:
                    break
        if len(xs)!=qty:
            raise ValueError("not enough primes in the declared interval")
        pool[mask]=xs
    arms=[[p for mask,k in tab.items() for p in pool[mask][:k]] for tab in tables]
    assert all(len(a)==len(set(a)) for a in arms)
    assert all(n<3*p<2*n for arm in arms for p in arm)
    # Recompute from true divisibility at every subset before using the fast lookup.
    allrows=[]
    for tab,arm in zip(tables,arms):
        vals=[sum(all((n-p)%r for j,r in enumerate(q) if mask>>j&1) for p in arm)
              for mask in range(1<<cards)]
        assert vals==[survive(tab,mask) for mask in range(1<<cards)]
        allrows.append(vals)
    times=list(range(cards+1))
    def history(vals):
        hist=Counter()
        for perm in permutations(range(cards)):
            state=0
            row=[vals[0]]
            for i in perm:
                state|=1<<i
                row.append(vals[state])
            hist[tuple(row)]+=1
        return hist
    ha,hb=map(history,allrows)
    def view(hist,ids):
        obs=Counter()
        for row,count in hist.items():
            obs[tuple(row[i] for i in ids)]+=count
        return obs
    for r in (1,2):
        for ids in combinations(times,r):
            assert view(ha,ids)==view(hb,ids)
    ts=[3,4,5]
    def moment(hist):
        return sum(prod(row[i] for i in ts)*k for row,k in hist.items())
    moments=[moment(h) for h in (ha,hb)]
    assert moments[0]>moments[1]
    denom=factorial(cards)
    def variation(h,g):
        return str(Q(sum((h-g).values()),denom))
    direct=next(i for i,(x,y) in enumerate(zip(*allrows)) if x!=y)
    return dict(N=n,primes=[sorted(g) for g in arms],cards=q,
                hit_sets=[[sorted(q[j] for j in range(cards) if (n-p)%q[j]==0) for p in sorted(g)] for g in arms],
                permutations=denom,single_times=cards+1,pairs=cards*(cards+1)//2,
                triple=ts,products=moments,expected_gap=str(Q(moments[0]-moments[1],denom)),
                triple_TV=variation(view(ha,ts),view(hb,ts)),all_TV=variation(ha,hb),
                named=[ [q[j] for j in range(cards) if direct>>j&1], [v[direct] for v in allrows]])


def experiment():
    cfg=json.loads((HERE/"history-plan.json").read_text())
    cases=[ring(k) for k in cfg['rings']]+cfg['transfer']
    return dict(controls=[structured(c) for c in cases],integer=real(cfg['integer']))


if __name__=="__main__":
    result=structured(json.load(sys.stdin)) if sys.argv[1:]==["-"] else experiment()
    print(json.dumps(result,ensure_ascii=False,separators=(",",":")))
