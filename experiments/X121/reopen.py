"""Keep all original controls. Test which quantifier made a difference."""
from math import log,fsum
from pathlib import Path
import json
from collections import Counter
from bisect import bisect_left,bisect_right
from integer import groups,sieve
from law import gains

HERE = Path(__file__).resolve().parent


def cap(lp,n,a,b):
    start=(n+2)//3
    end=n-start
    def cell(x):
        return ((x-start)*4//(end-start+1),x%30)
    def rough(x):
        return lp[x]**b>=x**a
    primes={x for x in range(start,end+1) if lp[x]==x}
    miss={x for x in primes if n-x in primes}
    low=groups([p for p in range(2,start) if lp[p]==p and p**b<=end**(b-a)],lambda p:p%30)
    zero={p for v in low.values() for p in v[:len(v)//2*2:2]}
    offers={x for x in range(start,end+1) if lp[x] in zero and rough(x)}
    # Fix the pool, even the tie-break: when both endpoints are being
    # offered, use the smaller one. No optimization after reading quotas.
    clear={x for x in offers if not rough(n-x)}
    actual={x for x in offers if n-x not in primes and (n-x not in offers or x<n-x)}
    assert clear<=actual
    rows={}
    for need,demand in (("both",miss),("one",{x for x in miss if x<=n-x})):
        for label,available in (("rough",clear),("true",actual)):
            filled=[]
            for cost in (cell,lambda x:cell(x)[0],lambda x:0):
                quota=Counter(map(cost,demand))
                chosen={x for k,v in groups(available,cost).items() for x in v[:quota[k]]}
                trial=(primes-demand)|chosen
                assert not any(n-x in trial for x in trial)
                if need=="both":
                    assert not any(n-x in primes for x in trial)
                if len(chosen)==len(demand):
                    assert Counter(map(cost,trial))==Counter(map(cost,primes))
                filled.append(len(demand)-len(chosen))
            rows[need+"-"+label]=filled
    return dict(N=n,need=len(miss),supply=[len(clear),len(actual)],deficits=rows)


def floor_root(n,k):
    lo,hi=0,1
    while hi**k<=n:
        hi*=2
    while hi-lo>1:
        mid=(hi+lo)//2
        if mid**k<=n:
            lo=mid
        else:
            hi=mid
    return lo


def price(lp,ps,p,a,b,k):
    assert lp[p]==p
    target=p**a
    # p as the larger factor, or p as the smaller factor.
    lower=bisect_left(ps,floor_root(p**a-1,b-a)+1)
    upper=bisect_right(ps,floor_root(p**(b-a),a))
    candidates=ps[lower:upper]
    def add(less):
        return fsum((1+log(q)/log(p))**(k-1)/q for q in candidates
                    if q!=p and (q<p)==less and min(p,q)**b>=target*q**a)
    return [round(add(False),8),round(add(True),8)]


def experiment(plan):
    cases=plan["same"]+plan["fresh"]
    pts=sum(plan["anchors"],[])
    nmax=max(max(cases),max(floor_root(max(pts)**(b-a),a) for a,b in plan["tau"]))
    lp=sieve(nmax)
    ps=[n for n in range(2,nmax+1) if lp[n]==n]
    out=[]
    for a,b in plan["tau"]:
        row=dict(tau=[a,b],response={},basis={})
        for k in (1,2):
            row["response"][k]=[[p,*price(lp,ps,p,a,b,k)] for p in pts]
            row["basis"][k]=[round(float(x),8) for x in gains(a,b,k)[:2]]
        row["real"]=[cap(lp,n,a,b) for n in cases]
        out.append(row)
    return out


if __name__=="__main__":
    plan=json.loads((HERE/"reopen.json").read_text())
    print(json.dumps(experiment(plan),ensure_ascii=False,indent=1))
