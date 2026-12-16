#!/usr/bin/env python3
"""Replay direct coverage and low-level weights on a distinct, rational grid."""
from itertools import combinations
from collections import Counter
import json,sys

def parts(n,k,l=1):
    if k==1:
        if n>=l:yield n,
    else:
        for j in range(l,n//k+1):
            for r in parts(n-j,k-1,j):yield (j,)+r

def check(m):
    assert m%2==1 and m>1
    G=32*200
    N=m*G
    C=[tuple(x*G for x in p) for p in parts(m,3) if 2*p[-1]<m]
    Q=[tuple(x*G for x in p) for p in parts(m,4) if 2*p[-1]<m]
    D=N*89//200
    def cut(p,t):
        x=sum(p)
        return any(d<t and 32*(4*x-3*d)<25*N+32*t and 4*x-d-t<2*N
                   for i in range(1,len(p)) for r in combinations(p,i) for d in [sum(r)])
    def fac(p,u):
        x=sum(p)
        return any(4*x-2*N+u<sum(r)<2*N-3*x-2*u
                   for i in range(len(p)+1) for r in combinations(p,i))
    def L(a): return min(N,max(0,5*a-N))
    def K(a,b):
        e,f=a>D,b>D
        return 8*(e*L(b)*(not f)+f*L(a)*(not e))+3*N*(e and f)
    def e0(c,d):return 16*N-sum(K(a,b) for a in c for b in d)
    def units(x):return [v//G for v in x]
    def H(q,d):
        a,b,c=d
        s=list(q)
        if a not in s:return 0,1
        s.remove(a)
        return q.count(a)*(s.count(b)+s.count(c)),d.count(a)*(1+(b==c))
    totals=Counter()
    witness={}
    for i,c in enumerate(C):
        for d in C[:i+1]:
            g=e0(c,d)
            if g<0:
                assert 200*(N//2-c[0]-d[0])>=9*N//2
                totals['negative_e']+=1
                witness.setdefault('negative_e',[units(c),units(d),g])
            if c[0]+d[0]>N//2:assert g>=0
    for q in Q:
        u,v,w,t=q
        merges=Counter(tuple(sorted((x,y,N-x-y))) for x,y in combinations(q,2) if 2*(x+y)>N)
        assert sum(merges.values())==3
        deg=[sum(a+b<N//2 for j,b in enumerate(q) if j!=i)-1 for i,a in enumerate(q)]
        assert deg==([2,0,0,0] if u+t<N//2 else [1,1,1,-1])
        W=min(w,u+v)
        pset=[u,v,w,u+v,u+w,v+w]
        ZQ=min(max(p,103*N//32-4*t-3*p) for p in pset)
        z=min(N//2,ZQ,2*(u+v))
        for c0 in C:
            a,b,c=c0
            raw=2*(u+v+a)<N or fac(q[:3],0) or fac(c0[:2],u) or cut(q[:3],c) or cut(c0[:2],t)
            geom=2*(u+v+a)<N or 2*u<min(2*a-4*N+8*c,b-2*N+4*c) or t>max(b,4*a+b-25*N//32) or W>2*N-4*t or c>ZQ
            assert raw==geom
            totals['checked']+=1
            if raw:continue
            totals['B']+=1
            assert 24*t<=11*N and c<=z and (t<=D or 100*c<=44*N)
            for d,n in merges.items():
                if d[0]+a>=N//2:continue
                num,den=H(q,d)
                assert num==n*den
                totals['K_splits']+=n
                if d[0]==d[1] or d[1]==d[2]:
                    totals['ties']+=n
                    witness.setdefault('ties',[units(q),units(c0),units(d),num,den])
                if e0(c0,d)<0:totals['negative_K_splits']+=n
            for s in c0:
                f=sum(k*K(p,s) for k,p in zip(deg,q))
                plus=0
                if t<3*N//10 and u>N//5 and s>D:
                    plus=4*(4*(5*u-N) if u+t<N//2 else 2*(3*N-10*t))
                assert plus==max(f,0)
                if plus>0:
                    totals['43F']+=1
                    witness.setdefault('43F',[units(q),units(c0),s//G,plus])
                if f>=0:continue
                assert 10*t>3*N and 2*(u+t)>N
                if t<=D:
                    assert s>D
                    assert -f==8*(L(t)+min(0,5*t-2*N,5*(t+u)-3*N,5*(t+u+v)-4*N))
                    b1=(3*N//2+2*u+v)//4;b2=(3*N+4*u)//7
                    l1=(199*N//32-t+3*u)//13;l2=N//2+u+v-t;l3=2*(55*N//32-t)//5
                    b21=(2*N+2*u-t)//4
                    assert s<=max(min(b1,l2),min(b1,l1,l3),min(b2,l2,b21),min(b2,l3))
                    totals['42a']+=1
                else:
                    assert -f==8*L(s)
                    assert s>=max(N//5,N-2*z,N//2-u-v,(2*(t+9*N//32)+6)//7)
                    totals['42b']+=1
    return {'grid':m,'scale_k':4*N,'counts':dict(totals),'examples':witness}
if __name__=='__main__':
    print(json.dumps([check(b) for b in (31,49,57)],indent=2))
