"""Compile a finite antichain into two integer point sets and test read schedules."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
from math import prod,isqrt
from pathlib import Path
import sys,json

HERE=Path(__file__).resolve().parent


def sensors(n):
    q=5
    while n:
        if all(q%j for j in range(2,isqrt(q)+1)):
            yield q
            n-=1
        q+=2


def make(routes,plain=False):
    edges=[tuple(sorted(e)) for e in routes]
    if not edges or any(not e or len(e)!=len(set(e)) for e in edges):
        raise ValueError("nonempty sets of distinct labels required")
    if any(set(e)<=set(f) or set(f)<=set(e) for e,f in combinations(edges,2)):
        raise ValueError("use exactly the distinct minimal sets")
    names=sorted({v for e in edges for v in e})
    p=dict(zip(names,sensors(len(names))))
    M=prod(p.values())
    basis={v:(M//q)*pow(M//q,-1,q) for v,q in p.items()}
    X=[0,2*M]
    masses=[]
    for e in edges:
        even=len(e)%2==0 and not plain
        before=len(X)
        for a in product(*([(-2,-1,1,2) if even else (-1,1)]+[(-1,1)]*(len(e)-1))):
            sign=((1 if abs(a[0])==1 else -1) if even else a[0])*prod(a[1:])
            if sign<0:
                continue
            x=sum(basis[v]*s for v,s in zip(e,a))%M
            x=x-M if 2*x>M else x
            X.append(M+x)
        masses.append((e,len(X)-before))
    Y=sorted(2*M-x for x in X)
    X.sort()
    assert len(set(X))==len(X)
    return p,X,Y,masses


def study(routes,query=None,emit=False):
    p,X,Y,atoms=make(routes)
    n=len(X)
    assert set(X)&set(Y)=={0,2*prod(p.values())}
    names=list(p)
    def compare(S):
        den=prod(p[i] for i in S)
        left=Counter(a%den for a in X)
        right=Counter(a%den for a in Y)
        acc=sum(b for e,b in atoms if set(e)<=set(S))
        assert sum((left-right).values())==acc
        assert all(left[t]==right[t] for t in left.keys()&right.keys())
        return Q(acc,n)
    def schedule(blocks):
        if len(set(v for g in blocks for v in g)-set(names)):
            raise ValueError("unknown label")
        return str(1-prod(1-compare(g) for g in blocks))
    tested=0
    for e,v in atoms:
        assert compare(e)==Q(v,n)
        for j in range(len(e)):
            assert compare(e[:j]+e[j+1:])==0
            tested+=1
    mode=[ [names], [[x] for x in names], [names[::2],names[1::2]],
           [[v for v in names if v[:1]==h] for h in sorted({v[0] for v in names})]]
    cut=len(names)//2
    masked=sorted(names,key=lambda v:sha256(v.encode()).digest())
    mode.extend([[names[:cut],names[cut:]],[masked[:cut],masked[cut:]]])
    alt=make(routes,True)
    assert sum((Counter(alt[1])-Counter(alt[2])).values())==sum(b for e,b in alt[3] if len(e)%2)
    matrix=dict(zip(('same','individual','alternate','initial','halves','hash_halves'),[schedule(t) for t in mode]))
    checks=0
    if len(names)<=9:
        for r in range(len(names)+1):
            for S in combinations(names,r):
                compare(S)
                checks+=1
        for bits in product((0,1),repeat=len(names)):
            L=[[v for v,b in zip(names,bits) if b==a] for a in (0,1)]
            ds=[prod(p[v] for v in row) for row in L]
            def full(X):
                return Counter((x%ds[0],y%ds[1]) for x in X for y in X)
            assert Q(sum((full(X)-full(Y)).values()),n*n)==Q(schedule(L))
    d0=sha256(json.dumps([X,Y],separators=(",",":")).encode()).hexdigest()
    result=dict(sensors=p,size=n,bits=X[-1].bit_length(),sha256=d0,
                atoms=atoms,prices=matrix,deletions=tested,full_subsets=checks,
                plain_lost=sum(len(e)%2==0 for e,v in atoms))
    if query is not None:
        result["custom"]=schedule(query)
    if emit:
        result['tables']=[X,Y]
    return result


def run():
    if len(sys.argv)>1:
        raw=json.load(sys.stdin if sys.argv[1]=="-" else open(sys.argv[1]))
        return study(raw['routes'] if 'routes' in raw else raw['value'],raw.get("schedule"),raw.get("emit",False))
    return dict(root=study(json.loads((HERE/"routes.json").read_text())['routes']),
                holdout=study(json.loads((HERE/"atlas-plan.json").read_text())['holdout'],emit=True))


if __name__=='__main__':
    print(json.dumps(run(),ensure_ascii=False,separators=(",",":")))
