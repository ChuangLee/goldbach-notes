"""Exact tests for three free factors, no external dependencies."""
from itertools import product
from math import gcd, isqrt, exp, log
from pathlib import Path
import json
def prime(n):
    return n>=2 and all(n%a for a in range(2,isqrt(n)+1))
def near(t,L=40):
    m=int(exp(L*t))
    return next(x for h in range(m) for x in (m+h,m-h) if prime(x))
def modcheck(q):
    # For Q squarefree compare the histogram modulo Q of the phase of S_Q
    # to the expansion of local Kl3. Compare in the cyclotomic quotient.
    fac=[p for p in range(2,q+1) if prime(p) and q%p==0]
    assert q==__import__('math').prod(fac)
    units=[x for x in range(q) if gcd(x,q)==1]
    xyz=[(x,y,pow(x*y,-1,q)) for x in units for y in units]
    def coeff(h,k,l):
        a=[0]*q
        for x,y,z in xyz: a[(h*x+k*y+l*z)%q]+=1
        return a
    # Schreier coordinates on product of p-th roots. At the last exponent
    # of each p, use the relation 1+z+...+z^(p-1)=0.
    def red(a):
        b=a[:]
        for p in fac:
            for j in range(q):
                if j%p==p-1 and b[j]:
                    c=b[j]
                    for l in range(0,q,q//p): b[(j+l)%q]-=c
        return b
    cache=[red(coeff(m,1,1)) for m in range(q)]
    counts=[0]*4
    for h,k,l in product(range(q),repeat=3):
        counts[(h==0)+(k==0)+(l==0)]+=1
        z=1
        for p in fac:
            j=sum(t%p==0 for t in (h,k,l))
            z*=1-p*j*(j-1)//2+(p*p+p)*(j==3)
        assert red(coeff(h,k,l))==[z*x for x in cache[h*k*l%q]],(q,h,k,l)
    return dict(q=q,zero_frequencies=counts,checks=sum(counts))
def regions(t,s):
    d,b,r=t; e,f,h=s
    x=d+b; y=e+f; w=x+y-1
    def old(a,b,Y):
        X=a+b
        for D in (a,b):
            if 2*X+3*Y<3 and w<D<4-5*X-2*Y: return True
            for k in (2,3):
                if 2*k*w<Y and 2*w+(2*Y-1)/(k-1)<D<X-(2*k-1)*w:return True
        return False
    def L(r,y): return 3*y+r<2 and 5*y-2*r<2 and 7*y<4
    def S(r,y): return 9*y-2*r<4 and 13*y+2*r<8 and 3*y<4*r and 5*y-2*r<2
    return dict(old=old(d,b,y) or old(e,f,x),Hleft=2*d+3*y<2,Hright=2*e+3*x<2,
                Lmax=L(r,y),Lmid=L(b,y),Smax=S(r,y),Smax_rev=S(h,x))
def witness(t,s):
    A=[near(u) for u in t];B=[near(u) for u in s]
    assert len(set(A+B))==len(A+B)
    X=__import__('math').prod(A);Y=__import__('math').prod(B);N=X+Y
    assert N%2==0 and .2<X/N<.8
    u=[log(z)/log(X) for z in A];v=[log(z)/log(Y) for z in B]
    x=[sum(u[:-2]),u[-2],u[-1]]
    assert x[0]<x[1]<x[2]<.5 and v[0]<v[1]<v[2]<.5
    band=.00001
    def hit(a,b): return abs(a-b)<band
    def left(u):
        counts=[0,0,0]
        for cls in product(range(3),repeat=len(u)):
            if len(set(cls))<3: continue
            a,b,c=([u[i] for i,j in enumerate(cls) if j==k] for k in range(3))
            if hit(sum(a),x[0]) and hit(sum(b),x[1]):
                counts[0]+=1
                counts[1]+=len(a)==1
                counts[2]+=len(a)==len(b)==1
        return counts
    assert left(x)==[1,1,1]
    return dict(N=N,X=X,Y=Y,A=A,B=B,u=u,v=v,left_merged=x,regions=regions(x,v),
        three_left=left(x),actual_left=left(u),width=band)
if __name__=='__main__':
    data=dict(
        exact=[modcheck(q) for q in (2,3,5,6,10,15,21,30)],
        rows=[witness(*z) for z in [
        ((.065,.075,.415,.445),(.20,.325,.475)),
        ((.13,.16,.345,.365),(.20,.34,.46)),
        ((.29,.345,.365),(.20,.34,.46)),
        ((.10,.138,.362,.40),(.20,.34,.46)),
        ((.11,.14,.315,.435),(.21,.326,.464))]])
    a,b,c,d,e=data['rows']
    assert a['regions']['Hleft'] and a['actual_left']==[1,0,0]
    assert all(not z['regions'][r] for z in (b,c,d,e) for r in ('old','Hleft','Hright'))
    assert b['regions']['Lmax'] and b['actual_left']==[1,0,0]
    assert c['regions']['Lmax'] and c['actual_left']==[1,1,1]
    assert d['regions']['Lmid'] and not d['regions']['Lmax']
    assert e['regions']['Smax'] and not e['regions']['Lmax']
    print(json.dumps(data,indent=2))
