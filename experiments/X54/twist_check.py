"""Checks for TWIST.md. Build two actual square exceptions and two six-row corrections."""
from itertools import combinations
from math import isqrt
from odd_path import sieve, trial_prime, boundary_graph, odd_walk, simple_path
import json

def factor(x):
    out=[]
    d=2
    while d*d<=x:
        while x%d==0:
            out.append(d)
            x//=d
        d+=1
    if x>1:out.append(x)
    return out

def signs(x):
    fs=factor(x)
    l=(-1)**len(fs)
    return (l if len(fs)==len(set(fs)) else 0),l

def trial(X,N,U,tag,square=True,depth=1):
    s=sieve(X)
    lo=N-X
    hi=X
    used=set()
    def supplies(d,k):
        a=[]
        for q in range(max(U+1,(lo+d-1)//d),hi//d+1):
            if s[q] and s[N-d*q] and d*q not in used:
                a.append(d*q)
                if len(a)==k:return a
        return []
    def audit(sign,name):
        assert set(sign).isdisjoint(used)
        assert all(lo<=x<=hi and trial_prime(N-x) for x in sign)
        assert all(v in (-1,1) for v in sign.values())
        if square:
            assert all(not any(x%d==0 for d in range(X//(2*U)+1,U+1)) for x in sign)
        assert len(set(sign))==len(sign)
        mu=sum(w*signs(x)[0] for x,w in sign.items())
        lam=sum(w*signs(x)[1] for x,w in sign.items())
        price=sum(w*int(trial_prime(x)) for x,w in sign.items())
        for d in range(1,U+1):
            assert sum(w for x,w in sign.items() if (N-x)%d==N%d)==0
        used.update(sign)
        return dict(name=name,mu=mu,liouville=lam,deltaG=price,
                    rows=[[x,N-x,w,factor(x)] for x,w in sorted(sign.items())])
    def units(x,weight,b):
        sign={x:weight}
        for d,k in b.items():
            rows=supplies(d,abs(k))
            if not rows:return None
            for r in rows:
                assert r not in sign
                sign[r]=-weight*(1 if k>0 else -1)
        return sign
    def square1():
        for p in range(isqrt(U)+1,2*isqrt(U)+40):
            if not s[p]: continue
            for q in range(max(U//p+1,(lo+p*p-1)//(p*p)),min(X//(2*U),hi//(p*p))+1):
                if q!=p and s[q] and s[N-p*p*q]:
                    selected=units(p*p*q,1,{1:-1,p:1,q:1})
                    if selected:return audit(selected,'p^2 q')
        raise ValueError('missing p^2 q')
    def square2():
        bound=X//(2*U)
        ps=[p for p in range(isqrt(U)+1,4*isqrt(U)+1) if s[p]]
        abc=[p for p in range(3,bound//min(ps)+1) if s[p]]
        for P in ps:
            for a,b,c in combinations(abc,3):
                if P in (a,b,c) or max(P*c,a*b*c)>bound or min(P*P,P*a*b)<=U:continue
                x=P*P*a*b*c
                if not (lo<=x<=X and s[N-x]): continue
                base={1:2,P:-2,a:-1,b:-1,c:-1,P*a:1,P*b:1,P*c:1,a*b*c:1}
                selected=units(x,-1,base)
                if selected:return audit(selected,'P^2 a b c')
        raise ValueError('missing P^2 a b c')
    def trio(scale=None):
        for p in ([scale] if scale else (3,5,7,11)):
            if N%p==0:continue
            abc=[q for q in range(max(p+2,17 if depth>1 else 3),X//(2*U*p)+1,2) if s[q]]
            for a,b,c in combinations(abc,3):
                if a*b<=U: continue
                x=p*a*b*c
                if not (lo<=x<=hi and x not in used and s[N-x]): continue
                selected=units(x,1,{p:-2,p*a:1,p*b:1,p*c:1})
                if selected:return audit(selected,str(p)+' times 3-for-3')
        raise ValueError('no triple')
    if square:
        parts=[square1(),square2(),trio(),trio()]
        expect=[(-3,-4,1),(-9,-8,2),(6,6,0),(6,6,0)]
    else:
        parts=[]
        banned=set()
        for _ in range(3):
            g=boundary_graph(X,N,U,lo,hi,s)
            g={p:[q for q in ns if q not in banned] for p,ns in g.items() if p not in banned}
            path=simple_path(g,U,odd_walk(g,U))
            assert path and len(set(path))==len(path)
            banned.update(path)
            selected={p*q:(-1)**(j+1) for j,(p,q) in enumerate(zip(path,path[1:]))}
            selected[supplies(1,1)[0]]=1
            parts.append(audit(selected,'chain and one prime'))
        expect=[(-2,-2,1)]*3
        if depth==1:
            parts.append(trio())
            expect.append((6,6,0))
        else:
            for m in [3,5,15]:
                parts.append(trio(m))
                expect.append((-6*signs(m)[0],-6*signs(m)[1],0))
    assert [(b['mu'],b['liouville'],b['deltaG']) for b in parts]==expect
    signs_all={x:w for p in parts for x,prime,w,fs in p['rows']}
    ns=[x for x in signs_all if signs(x)[0]==0]
    assert len(ns)==(2 if square else 0)
    assert sum(signs_all.values())==0
    assert sum(signs(x)[0]*w for x,w in signs_all.items())==sum(signs(x)[1]*w for x,w in signs_all.items())==0
    firstdiff=next(d for d in range(2,U+1) if any(sum(w*signs(x)[j] for x,w in signs_all.items() if x%d==0) for j in (0,1)))
    if depth==2:
        assert firstdiff==15
        for d in (3,5):
            assert sum(x%d==0 for x in signs_all)==12
    return dict(X=X,N=N,U=U,tag=tag,depth=depth,rows=len(used),square_exceptions=ns,deltaG=3,mu=0,liouville=0,
                exact_A_through=U,first_twist_difference=firstdiff,
                no_divisors_in_open_closed=[X//(2*U),U] if square else None,row_schema=['x','N−x','w','factorization'],parts=parts)
if __name__=='__main__':
    cases=[(8000000,12800006,3100,'initial'),(9100000,14000002,3200,'second')]
    print(json.dumps([trial(*c,square=k,depth=d) for c in cases for k,d in ((True,1),(False,1),(False,2))],indent=2,ensure_ascii=False))
