"""Exact coefficient checks for WAVE, UNIVERSAL and the Veronese step.
Standard Python. No discretisation of the PDE. Emit raw tables as JSON.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import isqrt, comb
import json


def times(x,y):
    # Q(sqrt(2))
    a,b=x
    c,d=y
    return (a*c+2*b*d, a*d+b*c)


def minus(x,y):
    return tuple(a-b for a,b in zip(x,y))


def plus(x,y):
    return tuple(a+b for a,b in zip(x,y))


def scale(a,x):
    return tuple(a*t for t in x)


def expand(k):
    first,*v = k
    assert abs(first)==1
    return tuple(k) + tuple(first*a*b for i,a in enumerate(v) for b in v[i:])


def eqs(k,offset):
    # Open iff u² = input + offset. w is free on the open branch.
    q,p,h,b,v,u,w = k[:7]
    main = [b*(b-q), (q-b)*u, (q-b)*w, (q-b)*v,
            q*v-b*p, u*u-q*(v+offset*b)]
    if len(k)>7:
        assert len(k)==7+comb(7,2)
        main.extend(q*(x-y) for x,y in zip(k[7:],expand(k[:7])[7:]))
    return main


def amplitudes(k,offset,t):
    # cos(1 z), cos(2 z), ...  Coefficients in the scalar energy
    # divided by -(epsilon), -(epsilon²/2), epsilon, ...
    q,p,h = k[:3]
    lin = (p,-h)
    return [minus(scale(q,lin),t),minus(times(lin,lin),times(t,t))]+[
        (c,0) for c in eqs(k,offset)]


def cheb_values(count,x):
    a,b=Q(1),x
    for _ in range(count):
        yield b
        a,b=b,2*x*b-a


def raw_energy(k,offset,t,z,eps):
    # Independent evaluation of (2) and (3), z means cos(z).
    q,p,h = k[:3]
    base = (sum(w*w for w in k),0)
    lin = (p,-h)
    base = plus(base,scale(-eps*z*q,lin))
    base = plus(base,scale(-eps**2*(2*z*z-1)/2,times(lin,lin)))
    dots=eqs(k,offset)
    base = plus(base,(eps*sum(a*b for a,b in zip(
        list(cheb_values(len(dots)+2,z))[2:],dots)),0))
    pterm = plus(scale(-eps*z,t),scale(eps**2*(1-z*z),times(t,t)))
    return minus(base,pterm)


def strain(cmd,offset,t):
    eps=Q(1,100000)
    good=all(x==(0,0) for x in amplitudes(cmd,offset,t))
    # A finite set of actual rational evaluations of the analytic family.
    vals=[raw_energy(cmd,offset,t,z,eps) for z in [Q(-1),Q(1),Q(1,3),Q(0)]]
    predicted=minus((sum(u*u for u in cmd),0),scale(eps**2/2,times(t,t)))
    assert good == all(x==predicted for x in vals)


def cases():
    seeds=[]
    a,b=1,0
    for _ in range(10):
        a,b=times((a,b),(3,2))
        assert times((a,b),(a,-b))==(1,0)
        seeds.append((a,b))
    rows=[]
    for offset in [1,-1,5]:
        for j,(a,b) in enumerate(seeds,1):
            t=(a,-b)
            s=a+offset
            have=s>=0 and isqrt(s)**2==s
            us=sorted(set([0,-1,1]+[i*(isqrt(max(s,0))+h)
                for i,h in product((-1,1),(-1,0,1))]))
            valid=[]
            for q,key,u,w in product((-1,1),(-1,0,1),us,range(-3,4)):
                k=(q,q*a,q*b,key,key*a,u,w)
                ok=not any(eqs(k,offset))
                assert ok==all(x==(0,0) for x in amplitudes(k,offset,t))
                if ok:
                    valid.append(k)
            expected=2+(2*7*(1 if s==0 else 2) if have else 0)
            assert len(valid)==expected
            lift=[expand(k) for k in valid]
            for k in lift:
                assert not any(eqs(k,offset))
            def spectrum(X):
                c=Counter(minus(v,u) for v in X for u in X if v!=u)
                return dict(distinct=len(c),max=max(c.values(),default=0),
                            unit_steps=sum(r for v,r in c.items() if sum(t*t for t in v)==1))
            old,new=spectrum(valid),spectrum(lift)
            assert new["max"]<=2 and not new["unit_steps"]
            k=lift[-1]
            for pos in [None,1,2,4,7,len(k)-1]:
                h=list(k)
                if pos is not None:
                    h[pos]+=1
                    assert any(c!=(0,0) for c in amplitudes(h,offset,t))
                strain(h,offset,t)
            rows.append(dict(j=j,offset=offset,seed=t,open=have,
                             count=len(valid),pre=old,post=new,
                             first_positive=next((k for k in valid if k[3]==1),None)))
    return rows


def flat():
    # A free positively oriented ring signal is measured through the
    # space-time Fourier autocorrelation of its coefficients.
    tests=[]
    for r in range(1,6):
        base=None
        winding=set()
        count=0
        for switch in product((0,1),repeat=r):
            coeff={}
            for s in product((0,1),repeat=r):
                p=tuple(4*bit-1 for bit in s)
                coeff[p] = 2**sum(i==j for i,j in zip(s,switch))
            winding.add(max(coeff,key=coeff.get))
            density=Counter()
            for u,cu in coeff.items():
                for v,cv in coeff.items():
                    delta=minus(u,v)
                    energy=sum(i*i-j*j for i,j in zip(u,v))
                    density[(delta,energy)]+=cu*cv
            if base is None:
                base=density
            assert base==density
            count+=1
        assert count==len(winding)==2**r
        tests.append(dict(r=r,states=count,modes=len(base),zero_mode=base[((0,)*r,0)]))
    return tests


if __name__=="__main__":
    print(json.dumps(dict(flat=flat(),variables=["k0","p","h","gate","input","u","w"],
                          admissible_free_wire=[-3,3],test="u^2=p+offset",
                          wave_input="t=a-b*sqrt(2)",compiled=cases()),indent=2))
