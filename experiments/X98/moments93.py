#!/usr/bin/env python3
"""X98. Symmetric polynomial weights on cycle atoms. Standard library only.
Geometry (solve, determinant, chart, split) and integer monomial encoding
are from cycle93.py.  All examples and weights are in EXAMPLES below.
"""
import json
from math import comb,lcm,prod,factorial
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations

EXAMPLES = [
    (F(3,8), 5, 6, (
        (10000000000000, 2313488419087, 10000000000000, -6706514086619, -10000000000000, 2164337345702, -10000000000000, 4999253053722, 5789986933580, -494523191262, -250099427709),
        (6520064763030, -245940726737, -9196800044983, 936416480211, 9045577565641, -2539751057941, -10000000000000, -2798231671622, 10000000000000, -3479992328202, 347798292405),
        (-5294232841846, 10000000000000, -9602736003942, 2351302636396, 3357194145933, 1236841408472, -5570222063735, -2385373541512, -1396155782498, 620100647261, 277863265826),
    )),
    (F(1,3), 6, 6, (
        (10000000000000, -5650900921139, -10000000000000, 4132345490762, 6509102131660, 775816651753, 7351488854525, -5479985417442, -10000000000000, 6232604673928, -1699852499921),
        (-3262167328693, 2390695137479, 10000000000000, -6976579610308, -3260853573061, -3564991579899, -10000000000000, 6919472879355, 9228184287338, -1577411727091, -4117749588),
        (-1701503451443, 6275055698821, -10000000000000, 1583630973767, 7633523126545, 1012660918389, -6891037571673, -7852129972127, 1267385064622, 134560443625, -177542648471),
    )),
]

def solve(rows):
    n=len(rows)
    a=[list(map(F,r)) for r in rows]
    for i in range(n):
        k=next((j for j in range(i,n) if a[j][i]),None)
        if k is None:return
        a[i],a[k]=a[k],a[i]
        u=a[i][i]
        a[i]=[q/u for q in a[i]]
        for j in range(n):
            if i!=j and a[j][i]:
                c=a[j][i]
                a[j]=[q-c*t for q,t in zip(a[j],a[i])]
    return tuple(r[-1] for r in a)
def determinant(rows):
    a=[list(v) for v in rows]
    d=F(1)
    for j in range(len(a)):
        p=next((h for h in range(j,len(a)) if a[h][j]),None)
        if p is None:return F(0)
        if p!=j:
            a[p],a[j]=a[j],a[p]
            d=-d
        d*=a[j][j]
        for h in range(j+1,len(a)):
            if a[h][j]:
                c=a[h][j]/a[j][j]
                a[h]=[x-c*y for x,y in zip(a[h],a[j])]
    return d

def chart(k,D,m):
    # z_i=i(t_i-t_{i+1}); t_j=sum_{i>=j} z_i/i, 1-based.
    extra={0:[(1,-1,D)],1:[(1,1,D),(1,-1,2*D),(2,-1,D)],
           2:[(1,1,2*D)],3:[(2,1,D)]}[m]
    verts=set()
    for n in range(1,min(3,k)+1):
        for I in combinations(range(1,k+1),n):
            for J in combinations(extra,n-1):
                u=solve([[1]*n+[1]]+[[F(int(i>=j),i) for i in I]+[b] for j,s,b in J])
                if not u or min(u)<=0:continue
                t=tuple(sum((h/i for i,h in zip(I,u) if i>=j),F(0)) for j in range(1,k+1))
                if all(s*(t[j-1]-b)>=0 for j,s,b in extra):verts.add(t)
    P=sorted(verts)
    facets=[]
    for j in range(k):
        facets.append(frozenset(i for i,t in enumerate(P) if t[j]==(t[j+1] if j+1<k else 0)))
    facets.extend(frozenset(i for i,t in enumerate(P) if t[j-1]==b) for j,s,b in extra)
    def triang(S,d):
        if len(S)<d+1:return
        if len(S)==d+1:
            yield tuple(sorted(S))
            return
        p=max(sorted(S),key=lambda i:sum(i in s for s in facets))
        faces=sorted(set(S&f for f in facets if p not in f and len(S&f)>=d),
                     key=lambda f:tuple(sorted(f)))
        for f in faces:
            for s in triang(f,d-1):yield (p,)+s
    seen=set()
    for s in triang(frozenset(range(len(P))),k-1):
        rows=tuple(sorted(P[i] for i in s))
        if rows in seen:continue
        seen.add(rows)
        if determinant(rows):yield rows

def add(dest,p,factor):
    if factor:
        for i,z in p.items():dest[i]+=factor*z
def mul(p,linear):
    out=defaultdict(int)
    for j,v in enumerate(linear):
        if v:
            shift=1<<(4*j)
            for t,z in p.items():out[t+shift]+=v*z
    return out

def split(V):
    k=len(V)
    i,j=max(combinations(range(k),2),key=lambda ij:sum((x-y)**2 for x,y in zip(V[ij[0]],V[ij[1]])))
    t=tuple((q+w)/2 for q,w in zip(V[i],V[j]))
    for h in (i,j):yield V[:h]+(t,)+V[h+1:]

@lru_cache(None)
def basis_set(R,low=2):
    if R<2:return ((),)
    return ((),)+tuple((a,)+b for a in range(low,R+1) for b in basis_set(R-a,a))
@lru_cache(None)
def shifts(h,j,R):
    # Return [(monomial,degree,coef)] for [y^mon s^degree] product(1+sum_{a=2}^R y_a E_{a,shift}(s)).
    T={((),0):1}
    for k in range(h):
        Q=defaultdict(int,T)
        for (m,d),c in T.items():
            for a in range(2,R-sum(m)+1):
                u=tuple(sorted((*m,a)))
                for i in (range(a+1) if k<j else [a]):
                    Q[u,d+i]+=c*factorial(a)//factorial(a-i)
        T=Q
    return T
def bounds(k,m):
    M=[0]*k
    if m==1:M[0]=1
    elif m==2:M[0]=2
    elif m==3:M[:2]=[1,1]
    return M
@lru_cache(None)
def terms(N,R,h,m):
    # Coefficient of monomial y^s and t^d, with implicit D^(h-1-d).
    L=factorial(N+R)
    C=defaultdict(int)
    for j in range(min(h,m)+1):
        for (s,i),c in shifts(h,j,R).items():
            v=h-1+i
            k=c*comb(h,j)*(-1)**j*(L//factorial(v))*factorial(h-1)
            for d in range(v+1):
                C[s,d]+=k*comb(v,d)*(-j)**(v-d)
    return {a:b for a,b in C.items() if b}

def values(V,D,m,N,R,W):
    k=len(V)
    M=bounds(k,m)
    B=lcm(D.denominator,*(t.denominator for v in V for t in v))
    Xs=[tuple(int(B*v[i]) for v in V) for i in range(k)]
    q=int(B*D)
    L=factorial(N+R)
    T={(0,()):{0:1}}
    I=(1,)*k
    # State b,s carries B^(b-step) q^|s| L^step.
    for step,X in enumerate(Xs):
        S=defaultdict(lambda:defaultdict(int))
        for (b,s),P in T.items():
            powers={(0,0):P}
            def get(x,y):
                if (x,y) not in powers:
                    powers[x,y]=mul(get(x,y-1),I) if y else mul(get(x-1,0),X)
                return powers[x,y]
            for h in range(1,N-k+step+2-b):
                for (u,d),v in terms(N,R,h,M[step]).items():
                    if sum(u)+sum(s)>R:continue
                    t=tuple(sorted(s+u))
                    if step==k-1 and not W.get((b+h,t)): continue
                    r=h-1+sum(u)-d
                    add(S[b+h,t],get(d,r),comb(b+h,h)*v*q**r)
        T=S
    P=defaultdict(int)
    for (b,r),Y in T.items():
        w=W.get((b,r))
        if not w:continue
        for _ in range(N-b+R-sum(r)):Y=mul(Y,I)
        add(P,Y,w*q**(R-sum(r))*B**(N-b))
    for X in Xs:P=mul(P,X)
    v=N+R
    assert v<16
    fac=[factorial(j) for j in range(v+1)]
    scale=L**k*B**N*q**R
    return P,scale,fac
def bezier(V,D,m,N,R,W):
    a,scale,fac=values(V,D,m,N,R,W)
    top,key=max(((abs(c)*prod(fac[(t>>(4*j))&15] for j in range(len(V))),t) for t,c in a.items()),default=(0,0))
    return F(top,scale*fac[-1]),len(a),a,scale,key
def evalat(t,D,m,N,R,W):
    T={(0,()):F(1)}
    for x,bound in zip(t,bounds(len(t),m)):
        S=defaultdict(F)
        for (b,s),y in T.items():
            for h in range(1,N-b+1):
                for j in range(min(bound,h)+1):
                    u=x-j*D
                    z=x*(-1)**j*comb(b+h,h)*comb(h,j)*u**(h-1)*y
                    for (v,i),c in shifts(h,j,R).items():
                        if sum(s)+sum(v)>R:continue
                        S[b+h,tuple(sorted(s+v))]+=z*c*(u/D)**i*factorial(h-1)/factorial(h+i-1)
        T=S
    return sum(y*W.get(n,0) for n,y in T.items())


def unpack(example):
    D,N,R,weights=example
    bs=basis_set(R)
    assert F(1,3)<=D<F(1,2) and R+N<16
    assert weights and len(weights)<=N and all(len(row)==len(bs) for row in weights)
    W={(n,r):z for n,row in enumerate(weights,N-len(weights)+1)
       for r,z in zip(bs,row) if z}
    return D,N,R,W

def certify(example,eta=F(1,10**15),gain=F(1,10**5)):
    D,N,R,W=unpack(example)
    assert all(b*D>1 for b,_ in W) and __debug__
    peak=evalat([F(1)],D,2,N,R,W)
    assert peak>0
    assert peak==bezier([(F(1),)],D,2,N,R,W)[0]
    error=eta*sum(b*(2*b-1)*abs(v)*b**len(s) for (b,s),v in W.items())
    target=peak*(1-gain)
    assert target+2*error<peak
    T=dict(D=str(D),N=N,R=R,W=[[n,s,w] for (n,s),w in W.items()],eta=str(eta),peak=str(peak),error=str(error),gain=str(gain),panels=[])
    def ce(x):return -(-x*10**12//1)
    for k in range(2,N+1):
        calls=0;depth=0;top=F(0);terms=0;vol=F(0)
        def walk(V,m,d):
            nonlocal calls,depth,top,terms
            calls+=1
            cap,h,A,B,t=bezier(V,D,m,N,R,W)
            if cap<=target:
                top=max(cap,top);terms+=h;depth=max(d,depth)
                return True
            for j,v in enumerate(V):
                z=F(abs(A.get((N+R)<<(4*j),0)),B)
                if z>target:
                    assert abs(evalat(v,D,m,N,R,W))==z
                    raise ValueError(('overshoot',k,m,d,v,z/peak))
            assert d<64
            return all(walk(U,m,d+1) for U in split(V))
        for m in range(4):
            for V in chart(k,D,m):
                vol+=abs(determinant(V))
                assert walk(V,m,0)
        assert vol==F(1,factorial(k))
        # For closed upper endpoints D=1/3, chart 0 at k=3 and chart 1
        # at k=2 reduce to singletons. Volumes do not test them.
        if D==F(1,3) and k in (2,3):
            m,t=(1,(2*D,D)) if k==2 else (0,(D,D,D))
            endpoint=abs(evalat(t,D,m,N,R,W))
            assert endpoint<=target
            top=max(top,endpoint)
            T.setdefault('isolated',[]).append(dict(k=k,chart=m,ratio_e12=ce(endpoint/peak)))
        row=dict(k=k,calls=calls,depth=depth,terms=terms,volume=str(vol),ratio_e12=ce(top/peak),cut_e12=ce((top+error)/(peak-error)))
        T['panels'].append(row)

    T['cap_e12']=max(row['cut_e12'] for row in T['panels'])
    assert T['cap_e12']<=999660000000
    return T

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    print(json.dumps([certify(example) for example in EXAMPLES],indent=2))
