"""Keep the whole high-layer sum signed. Check the Euler factors by enumeration."""
from folds import np, json, build, ROOT
from math import pi, log
from fractions import Fraction as Q


def local():
    checks = 0
    u,v=Q(3,5),Q(7,11)
    for p in (2,3,5,7,11,13):
        def weight(a,t):
            return 0 if not a%(p*p) else 1-t if not a%p else 1
        for n in range(p*p):
            ans=sum(weight(j,u)*weight(n-j,v) for j in range(p*p))/Q(p*p)
            h=Q(1,p)
            expected=(1-2*h+(h-h*h)*(2-u-v) if n%p else
                      1-h+(p-2+(n==0))*h*h*(1-u)*(1-v))
            assert ans==expected
            checks+=1
    return checks


def score(n,b,k,rolled):
    lo,m=n//4+1,n//2
    sl=slice(lo,n-lo+1)
    x,l=b[sl].copy(),k[sl].copy()
    if rolled:
        for j in range(30):
            ix=slice(m-lo+1+j,None,30)
            x[ix]=np.roll(x[ix],1)
            l[ix]=np.roll(l[ix],1)
    def pair(a,c):
        return (a*c[::-1]).mean()
    c=np.where(l%2==0,x,0.)
    d=np.where(l==2,x,0.)
    q=np.where(l==4,-x,0.)
    h=c-d+q
    a=pair(d,d-2*q)
    z=pair(h,2*c-h)
    qq=pair(q,q)
    assert abs(pair(c,c)-(a+z+qq))<1.e-8
    raw=pair(d,d)-2*pair(c.clip(min=0),(-c).clip(min=0))
    assert raw<=a+min(0,z)+1.e-8
    return {key:round(float(val),10) for key,val in
            dict(A=a,Z=z,QQ=qq,grouped=a+min(0,z),raw=raw,C=pair(c,c)).items()}


def model():
    d=log(2)
    q=pi*pi/6*d-.75*1.202056903159594
    h=.5-d+q
    a=d*(d-2*q)
    z=h*(2*d-2*q+h)
    s=json.loads((ROOT/'shapes.json').read_text())
    neg=q+sum(m['negative'] for m in s['layers'] if m['k'] in (6,8))
    assert abs(a+q*q+z-.25)<1.e-12
    return dict(D=d,Q=q,H=h,neg_through_8=neg,critical_if_only_D=d/2,
                raw_cap_using_only_D=d*d-2*d*neg,
                parity=[dict(t=t,A=(1-t)*a,Z=(1-t)*z,QQ=(1-t)*q*q,
                    grouped=(1-t)*(a+min(0,z)),C=(1-t)/4) for t in (0,.8,1)])


if __name__=='__main__':
    assert __debug__
    src=json.loads((ROOT/'folds.json').read_text())
    ns=[s['N'] for k in ('transfer','fresh') for s in src[k]]
    b,k,_,_=build(max(ns))
    pairs=[dict(N=n,real=score(n,b,k,False),rolled=score(n,b,k,True)) for n in ns]
    for old,new in zip(src['transfer']+src['fresh'],pairs):
        for mode in ('real','rolled'):
            assert abs(old[mode]['restricted']-new[mode]['raw'])<1.e-8
    print(json.dumps(dict(checked_residues=local(),model=model(),pairs=pairs),indent=1))
