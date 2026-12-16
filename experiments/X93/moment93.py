"""Finite arithmetic checks for MOMENT. Standard library only."""
from itertools import product
from math import gcd,prod,isqrt,log,exp
from fractions import Fraction as F
import json
def prime(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))
def near(u,L):
    a=int(exp(L*u))
    return next(p for j in range(a) for p in (a+j,a-j) if prime(p))
def row(x,y,q):
    h=x+y-1;v=x-y
    core=2*h+3*q-1+max(0,F(1,2)-2*q)+max(0,v)
    bad=2*h+v-(x+q)/2
    e=3*h+q+v-2*(x-q)+max(0,F(1,2)-2*q)+max(0,v)
    assert e==core
    ok=h<q<x and x>F(1,2) and y>F(1,2) and core<0
    if ok:assert bad<0 and q+v>0
    return ok,core,bad
def power(x,y,q,r):
    h=x+y-1;v=x-y
    z=h+3*q-1+max(0,F(1,2)-2*q)+2*h/r+max(0,q+v-2*q/r)
    assert r!=2 or z==row(x,y,q)[1]
    if x>=y:assert z>=row(x,y,q)[1]
    return h<q<x and x>F(1,2) and y>F(1,2) and z<0
def verify_orig():
    count=eligible=extra=rev=0
    for den in (35,64,77,116):
        for X in range(den//2+1,den*2//3+1):
            for Y in range(den//2+1,den*3//4+1):
                for D in range(1,X):
                    x,y,q=F(X,den),F(Y,den),F(D,den)
                    ok,c,b=row(x,y,q)
                    count+=1
                    eligible+=ok
                    extra+=ok and (x+y-1)+3*q>=F(25,32)
                    rev+=ok and x>y and (x+y-1)+3*q>=F(25,32)
    return dict(checked=count,eligible=eligible,old_second_fails=extra,old_second_fails_reverse=rev)
def physical(left,right,L=42):
    A=tuple(near(a,L) for a in left);B=tuple(near(a,L) for a in right)
    X,Y=prod(A),prod(B)
    assert len(set(A+B))==6 and (X+Y)%2==0 and .45<X/(X+Y)<.55
    def cut(t,m):
        den=100000
        b=int(log(t)/log(m)*den)
        assert m**b<t**den<m**(b+1)
        return b
    d,x,e,y=cut(A[0],X),cut(A[0]*A[1],X),cut(B[0],Y),cut(B[0]*B[1],Y)
    checks=set()
    for u,v,w,z in product((0,1),repeat=4):
        d1,x1,e1,y1=[F(i,100000) for i in (d+u,x+v,e+w,y+z)]
        assert d1<x1-d1<1-x1<F(1,2) and e1<y1-e1<1-y1<F(1,2)
        h=x1+y1-1
        checks.add((d1+e1<F(1,2),d1>4*x1-2 or e1>4*y1-2,
             h+3*min(d1,e1)<F(25,32),row(x1,y1,d1)[0],row(y1,x1,e1)[0],power(x1,y1,d1,4)))
    assert len(checks)==1
    return dict(A=A,B=B,X=X,Y=Y,N=X+Y,grid_lower_1e5=[d,x,e,y],
            K_F_PAIRnecessary_new_reverse_fourth=next(iter(checks)))
def divisors(n):return [d for d in range(1,n+1) if n%d==0]
def mu(n):
    return 0 if any(n%(p*p)==0 for p in range(2,isqrt(n)+1)) else (-1)**sum(prime(p) for p in divisors(n))
def hecke():
    # Pick arbitrary integer Satake traces at the primes.
    from functools import lru_cache
    @lru_cache(None)
    def lam(n):
        if n==1:return 1
        p=next(i for i in range(2,n+1) if n%i==0)
        return (p%7-3)*lam(n//p)-(lam(n//(p*p)) if n%(p*p)==0 else 0)
    for a,n in product(range(1,85),repeat=2):
        assert lam(a*n)==sum(mu(l)*lam(a//l)*lam(n//l) for l in divisors(gcd(a,n)))
        assert lam(a)*lam(n)==sum(lam(a*n//(l*l)) for l in divisors(gcd(a,n)))
    checks=0
    for length in range(1,51):
        u=[(j*j+length)%11-5 for j in range(length+1)]
        w=[0]*(length**2+1)
        for d in range(1,length+1):
            for i,j in product(range(1,length//d+1),repeat=2):w[i*j]+=u[d*i]*u[d*j]
        assert sum(w[m]*lam(m) for m in range(1,len(w)))==sum(u[j]*lam(j) for j in range(1,len(u)))**2
        checks+=1
    return dict(hecke_inversion=84**2,square_coefficients=checks)
def phases():
    checks=eq=0
    qs=(7,11,13,17)
    for p,q,r in product(qs,qs,(1,2,3,7,14)):
        for h,j in product((-2,-1,1,2),repeat=2):
            b,n=(p,h-j) if p==q else (p*q,h*q-j*p)
            if p!=q:assert gcd(n,b)==1
            for m in range(1,37):
                if gcd(m,r*b)!=1:continue
                a=F(h*pow(m,-1,r*p),r*p)-F(j*pow(m,-1,r*q),r*q)
                z=F(n*pow(m,-1,r*b),r*b)
                assert (a-z).denominator==1
                checks+=1
                eq+=p==q
    return dict(phase_checks=checks,equal_primes=eq)
if __name__=='__main__':
    rows=[physical((.233,.326,.441),(.2855,.2865,.428)),
          physical((.227,.331,.442),(.279,.294,.427)),
          physical((.24,.321,.439),(.284,.289,.427)),
          physical((.1998,.3502,.4500),(.3246,.3250,.3504))]
    assert all(z['K_F_PAIRnecessary_new_reverse_fourth'][:5]==(False,False,False,True,False) for z in rows[:2])
    assert not rows[2]['K_F_PAIRnecessary_new_reverse_fourth'][3]
    assert rows[-1]['K_F_PAIRnecessary_new_reverse_fourth']==(False,False,False,False,False,True)
    print(json.dumps(dict(rows=rows,regions=verify_orig(),algebra=hecke(),exact=phases()),indent=2))
