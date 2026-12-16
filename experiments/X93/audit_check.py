from collections import Counter
from fractions import Fraction as Fr
from itertools import product
from math import gcd

def val(x,p,j):
    if x==0:return j
    v=0
    while x%p==0:
        v+=1
        x//=p
    return v
stats=Counter()
for p,j in ((2,8),(3,6),(5,4),(7,3)):
    mod=p**j
    freq=Counter((a*b)%mod for a in range(mod) for b in range(mod))
    vals=Counter(val(a,p,j) for a in range(mod))
    hist=[]
    for k in range(j):
        z=Counter()
        for a,n in freq.items():z[a*p**k%mod]+=n
        hist.append(z)
    for alpha,beta,w in product(range(j),repeat=3):
        m=p**w
        raw=Fr(sum(n*hist[beta][(m-z)%mod] for z,n in hist[alpha].items()),mod**3)
        g=min(alpha,beta);pred=Fr(0)
        for l in range(min(beta-g,w-g)+1):
            for e,cnt in vals.items():
                if e and l<beta-g:continue
                k=min(j-g-l,alpha-g+e)
                n=w-g-l
                H=Fr((min(k,n)+1)*(p-1)+(k<=n),p)
                pred+=p**g*Fr(cnt,mod)*H
        assert raw==pred,(p,j,alpha,beta,w,pred,raw)
        stats['prime_power']+=1
        stats['nonunit_both']+=min(alpha,beta)>0
        stats['multistage']+=0<alpha<beta and w>alpha
        stats['no_solution']+=raw==0
        if alpha==beta==0 and w==0:assert raw==1-Fr(1,p*p)
        if alpha==1 and beta==w==0:assert raw==1-Fr(1,p)
print(stats,flush=True)

def parts(b,n,m=1):
    if n==1:
        if m<=b:yield (b,)
        return
    for x in range(m,b//n+1):
        for rest in parts(b-x,n-1,x):yield (x,)+rest
def pair(x,d,t,b):
    return 2*x>b and 0<d<t<x<b and 32*(4*x-3*d)<25*b+32*t and 4*x-d-t<2*b
stats=Counter()
for b in range(7,45):
    Qs=[q for q in parts(b,4) if 2*q[-1]<b]
    Cs=[c for c in parts(b,3) if 2*c[-1]<b]
    for (u,v,w,t),(a,r,c) in product(Qs,Cs):
        k=2*(u+v+a)<b
        f=any(min(p,b-t-p)>2*b-4*t for p in (u,v,w))
        f2=any(2*b-4*t<p<3*t-b for p in (u,v,w))
        both=any(2*b-4*c+u<p<3*c-b-2*u for p in (a,r))
        both2=a>2*b-4*c+u and r>2*b-4*c+2*u
        forward=any(pair(a+r,p,t,b) for p in (a,r))
        forward2=t>r and 32*(4*a+r-t)<25*b
        rev=any(pair(b-t,p,c,b) for p in (u,v,w,u+v,u+w,v+w))
        rev2=any(p<c and 96*p>103*b-128*t-32*c for p in (u,v,w,u+v,u+w,v+w))
        assert (f,both,forward,rev)==(f2,both2,forward2,rev2)
        stats['all']+=1
        stats['K']+=k;stats['F']+=f;stats['both']+=both
        stats['pair']+=forward;stats['reverse']+=rev
        if k or f or both or forward or rev:continue
        stats['B']+=1
        assert 24*t<=11*b and 6*(u+v)>=b
        for i,h in product(range(4),repeat=2):
            if i>=h:continue
            z=(u,v,w,t)
            d=sorted([z[i]+z[h]]+[k for j,k in enumerate(z) if j not in (i,h)])
            if 2*d[-1]>=b:continue
            if 400*(d[0]+a)<=191*b:
                assert 400*min(z[i],z[h])>=9*b
                stats['kappa_splits']+=1
print(stats)
