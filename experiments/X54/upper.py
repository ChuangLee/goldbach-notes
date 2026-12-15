"""Exact integer test of paid interval formulas on every row before table selection."""
from math import isqrt
from collections import Counter
from pathlib import Path
import json,sys

def audit(a,b,N,U):
    f=list(range(b+1))
    for p in range(2,isqrt(b)+1):
        if f[p]==p:
            for k in range(p*p,b+1,p):
                if f[k]==k:
                    f[k]=p
    f[1]=0
    isprime=lambda x: x>=2 and f[x]==x
    def factors(x):
        vals=[]
        while x>1:
            vals.append(f[x])
            x//=f[x]
        return vals
    assert a>U>=isqrt(b-1)+1 and a>=b//2 and b<=N-1
    coeff=Counter()
    # y=min(a/U, sqrt(a)/r). Test rational and square-root thresholds exactly.
    for r in range(1,isqrt(b)+1):
        bits=factors(r)
        if len(bits)!=len(set(bits)):
            continue
        mu=(-1)**len(bits)
        if r*r*a<=U*U:
            dmax=b*U//(a*r*r)
            def floor_c(d): return r*r*d*a//U
            def small_d(d): return d*U<=a
        else:
            dmax=isqrt(b*b//(a*r*r))
            def floor_c(d): return isqrt(a*(r*d)**2)
            def small_d(d): return r*r*d*d<=a
        for d in range(1,dmax+1):
            q=r*r*d
            if small_d(d):
                lo,c=a,2*mu
            else:
                lo,c=max(a,floor_c(d)),mu
            if q<=U:
                assert lo==a
            if lo<b:
                coeff[q,lo]+=c
    for p in range(2,isqrt(b)+1):
        if isprime(p):
            x=p*p
            while x<=b:
                if x>a:
                    assert x>U
                    coeff[x,a]-=2
                x*=p
    # For x in (a,b] and a>=b/2, the count at q=x picks that single address.
    values=[0]*(b+1)
    for (q,lo),c in coeff.items():
        if c:
            for x in range((lo//q+1)*q,b+1,q):
                values[x]+=c
    semi=Counter()
    semi[1,a]=2
    for p in range(2,U+1):
        if isprime(p):
            semi[p,a]-=1+(p*U<=a)
    for q in range(U+1,b*U//a+1):
        if isprime(q):
            semi[q,q*a//U]-=1
    exact=[0]*(b+1)
    for (q,lo),c in semi.items():
        if q<=U:
            assert lo==a
        for x in range((lo//q+1)*q,b+1,q):
            exact[x]+=c
    real=Counter()
    real.update({'rows':0,'prime_rows':0,'mod2_residual':0,'semi_residual':0,'semi_domain':0})
    for x in range(a+1,b+1):
        assert values[x]%4==2*int(isprime(x))
        if b//2<N-x<=b and isprime(N-x):
            real['rows']+=1
            real['prime_rows']+=int(isprime(x))
        fac=factors(x)
        if len(fac)==1 or (len(fac)==2 and fac[0]!=fac[1]):
            assert exact[x]==2*int(isprime(x))
            if b//2<N-x<=b and isprime(N-x):
                real['semi_domain']+=1
    paid=[(q,lo) for (q,lo),c in coeff.items() if q>U and c%4]
    exact_paid=[(q,lo) for (q,lo),c in semi.items() if q>U and c]
    return dict(a=a,b=b,N=N,U=U,all_integers=b-a,real=dict(real),
                general_windows=len(paid),semi_windows=len(exact_paid),
                general_distinct_moduli=len(set(q for q,lo in paid)),
                first_paid=sorted(paid)[:4])

cases=[(5000,10000,15000,100),(5000,10000,15000,372),
       (50000,100000,159236,317),(50000,100000,159236,763),
       (50000,100000,159236,3053),(50000,100000,159236,5566),
       (67000,100000,162998,6000),(32768,65536,98304,256)]
out=[audit(*row) for row in cases]
path=Path(__file__).with_name('upper.json')
if '--verify' in sys.argv:
    assert json.loads(path.read_text())==json.loads(json.dumps(out))
else:
    path.write_text(json.dumps(out,indent=2)+'\n')
for row in out:
    print(row)
