"""Exact margins, gcd reduction, and reciprocal/dispersion phase tests."""
from fractions import Fraction as F
from math import gcd, prod
from itertools import product
import json
def test(x,d,t,theta=F(7,32)):
    x,d,t=map(lambda u:F(u,1000),(x,d,t))
    q=x-d; H=x-t; M=1-t
    assert x>F(1,2) and 0<d<t<x
    e1=theta+M+4*x-3*d
    e2=e1-theta*(2*t+4*q-1)
    e3=4*x-d-t
    B=max(H+q,2*q); L=max(M,d+2*q)
    p=[theta+M+B+L,theta+1+H+3*q,M+2*theta*(M+d+q)+(1-theta)*B+(1-2*theta)*L,2*d+H+3*q]
    assert p==[e1,e1,e2,e3]
    margins=[t-d,2-e1,2-e2,2-e3]
    return {'exponents':[str(y) for y in (x,d,t)],'theta':str(theta),'margins':[str(y) for y in margins],
            'old_weil_margin':str(2+2*t-6*x+d),'pass':min(margins)>0}
def raw_gcd():
    out=dict(cases=0,n_values=0,empty=0,common=0,two_steps=0,rq_shared=0,nontrivial=0)
    for a,B,s,m,r,q in product([210,220,225,256,289,320,390,1000],[1,2,3,4,6,10],[1,2,3,4,6,8,9,12,15,25],range(1,16),[7,11,13,17],[7,11,13,17]):
        if gcd(a,r*q)>1:continue
        out['cases']+=1;out['rq_shared']+=gcd(r,q)>1
        L=r*q*s;g=gcd(B*m,L)
        c=gcd(B*m,s)
        expected=[] if a%g else [a//g*pow(B*m//g,-1,L//g)%(L//g), L//g]
        if a%c or gcd(B*m//c,r*q)>1:
            assert not expected
            out['empty']+=1
            continue
        a0=a//c; h=gcd(a0,s//c)
        aa=a0//h; mm=B*m//c; ss=s//(c*h)
        mod=ss*r*q
        assert gcd(mm*aa,mod)==1
        predicted=[h*(aa*pow(mm,-1,mod)%mod),h*mod]
        assert expected==predicted
        assert F(1,h*mod)==F(g,L)
        out['common']+=int(c>1)
        out['two_steps']+=int(c>1 and h>1)
        out['nontrivial']+=int(h>1)
        for n in [0,1,2,predicted[0],predicted[0]+1,predicted[0]+predicted[1]]:
            assert ((B*m*n-a)%L==0)==(n%h==0 and (mm*(n//h)-aa)%mod==0)
            out['n_values']+=1
    return out
def reciprocal():
    nums=diag=shared=0
    for a in (210,221,315,1000):
        for m,r,q1,q2,h1,h2 in product((8,11,13,16,17,21),(3,5,7,11,13),(5,7,9,11,13),(5,7,9,11,13),range(1,5),range(1,5)):
            b=q1*q2;n=h1*q2-h2*q1
            if gcd(a*m,r*b)>1:continue
            p=next(p for p in (2,3,5,7,11,13,17) if gcd(p,r*b)==1)
            num=a*h1*pow(m,-1,r*q1)*m*q2-a*h2*pow(m,-1,r*q2)*m*q1
            num+=a*n*pow(r*b,-1,p*m)*r*b-a*n
            assert num%(m*r*b)==0
            nums+=1;diag+=not n;shared+=gcd(q1,q2)>1
    return dict(identities=nums,zero=diag,common_q=shared)
if __name__=='__main__':
    good=[test(*v) for v in ((600,405,410),(601,409,412),(594,399,400))]
    bad=[test(*v) for v in ((510,250,400),(600,395,400),(602,405,410))]
    assert all(d['pass'] for d in good) and not any(d['pass'] for d in bad)
    print(json.dumps(dict(good=good,boundary=bad,gcd=raw_gcd(),phase=reciprocal()),indent=2))
