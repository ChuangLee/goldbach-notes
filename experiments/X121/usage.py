"""Independent capacity and endpoint accounting on the advertised integers.

Read primality with an Eratosthenes bit plane. Generate valid composites
for the two independent checks by products of ordered prime pairs.
"""
from bisect import bisect_left, bisect_right
from collections import Counter
from itertools import combinations
from math import isqrt, comb
import json
from integer import sieve
from joint import HERE,case


def primes(end):
    flags=bytearray([1])*(end+1)
    flags[0:2]=b"\x00\x00"
    for p in range(2,isqrt(end)+1):
        if flags[p]:
            flags[p*p::p]=bytes((end-p*p)//p+1)
    return flags,[x for x,ok in enumerate(flags) if ok]


def independent(n,lp,ps,a,b):
    data=case(lp,n,3,a,b,raw=True,spread=True)
    end=data["bounds"][-1]-1
    prime=set(ps[:bisect_right(ps,end)])
    factor={}
    for i,p in enumerate(ps):
        if p*p>end:
            break
        for j in range(i,bisect_right(ps,end//p)):
            q=ps[j]
            if p**(b-a)<q**a:
                break
            assert p*q not in factor
            factor[p*q]=(p,q)
    assert sum(t[1] for t in data["cells"])==len(factor)
    assert sum(n-p in prime for p in prime)==data["pp"]
    assert sum(n-x in factor for x in factor)==data["cc"]
    bounds=data["bounds"]
    answers={}
    for action in ("add","erase"):
        rec=data[action]
        tables=list(map(set,rec["tables"]))
        assert all(t-prime<=factor.keys() for t in tables)
        missing={p:sum(1<<i for i,t in enumerate(tables) if p not in t) for p in prime}
        assert set(missing.values())<={1,2,4}
        rows=[]
        for lo,hi in zip(bounds,bounds[1:]):
            idx=range(lo,hi)
            masks=Counter(missing[p] for p in idx if p in prime)
            sizes=[sum(p in t for p in idx) for t in tables]
            extra=[sum(p in t and p not in prime for p in idx) for t in tables]
            assert max(sizes)==min(sizes)==sum(masks.values())
            assert all(extra[i]==masks[1<<i] for i in range(3))
            rows.append([dict(masks),sizes,extra])
        assert rows==rec["report"]
        freq=Counter(x for t in tables for x in t-prime)
        assert all(missing[p] and missing[q] for x in freq for p,q in [factor[x]])
        direct=sum((x in tables[0]) and (n-x in tables[0]) for x in range(n+1))
        mixed=sum(p in prime and n-p in tables[0] for p in range(n+1))
        assert (direct,mixed)==(rec['pairs'],rec['with_P'])
        answers[action]=dict(pairs=direct,mixed=mixed,uses=dict(sorted(Counter(freq.values()).items())))
    assert data["add"]["report"]==data["erase"]["report"]
    assert 2*len(factor)<len(prime)<=3*len(factor)
    return dict(N=n,true_pairs=data['pp'],true_cc=data['cc'],bounds=bounds,report=rows,
                prime=len(prime),eligible=len(factor),budget_minus_cost=[r*len(factor)-len(prime)
                for r in [1,2,3]],**answers)


def batch(ps,flags,start,step,sizes):
    targets=[start+i*step for i in range(max(sizes))]
    pp=[]
    result=[]
    for n in targets:
        left=(n+2)//3
        pp.append({p for p in ps[bisect_left(ps,left):bisect_right(ps,n-left)] if flags[n-p]})
        if len(pp) not in sizes:
            continue
        degree=Counter(x for s in pp for x in s)
        common=[len(a&b) for a,b in combinations(pp,2)]
        exact=len(degree)
        mass=sum(map(len,pp))
        hist=Counter(degree.values())
        assert mass==sum(i*v for i,v in hist.items())
        assert sum(common)==sum(comb(i,2)*v for i,v in hist.items())
        assert mass-sum(common)<=exact<=mass
        assert exact-mass+sum(common)==sum(comb(i-1,2)*v for i,v in hist.items())
        # Mixed P+B vanishes iff all the PP endpoints are removed from B
        # when B is a subset of primes. Directly compare one real address set.
        assert all(not(s-degree.keys()) for s in pp)
        result.append(dict(t=len(pp),counts=list(map(len,pp)),total=mass,union=exact,
                       pairs=sum(common),peak=max(common,default=0),saved=mass-exact,
                       too_much=exact-mass+sum(common),degrees=dict(sorted(hist.items()))))
    return dict(first=start,step=step,counts=result)


def experiment():
    plan=json.loads((HERE/"copy-plan.json").read_text())
    size=plan["size"]
    nmax=max(plan["witnesses"]+[n+(max(size)-1)*d for n,d in plan["batches"]])
    flags,ps=primes(nmax)
    lp=sieve(max(plan["witnesses"]))
    assert all(flags[n]==(n==lp[n]) for n in range(2,len(lp)))
    return dict(witness=[independent(n,lp,ps,*plan['tau']) for n in plan["witnesses"]],
                batches=[batch(ps,flags,n,d,size) for n,d in plan["batches"]])


if __name__=="__main__":
    print(json.dumps(experiment(),ensure_ascii=False,separators=(",",":")))
