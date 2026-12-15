"""Exact rational certificate for PROJECT (8)-(9). Standard library only."""
from fractions import Fraction as Q
from math import comb, isqrt
import json


def gap(alpha, K=60, degree=3, weight=Q(4,5), beta=None):
    # z = 1-u in [0,p],  phi(1-z)=1+w(1-z/p)^a.
    p=1-alpha
    assert Q(3,4)<=alpha<1 and degree>=1 and weight>=0
    if beta is None:
        beta=alpha
    def moment(k, sq=False):
        poly=1+weight/Q(comb(k+degree+1,degree))
        if sq:
            poly+=weight/Q(comb(k+degree+1,degree))+weight**2/Q(comb(k+2*degree+1,2*degree))
        return p**(k+1)*poly/(k+1)
    J=[moment(i) for i in range(K+2)]
    F=[moment(i,True) for i in range(K+2)]
    h=J[0]
    def neglog(x):
        return sum(x**i/i for i in range(1,K+1))
    def logtail(x):
        return x**(K+1)/((K+1)*(1-x))
    log2=neglog(Q(1,2))
    s=1-log2
    m=log2-neglog(p)
    A=sum(J[:K+1])/2-log2*h
    D=(1-log2)*(F[0]-F[1])-sum(F[:K+1])/4
    D+=sum((F[i]-F[i+1])/i for i in range(1,K+1))
    D+=-h**2+sum(J[:K+1])*h
    D-=sum(sum(comb(k,i)*J[i]*J[k-i] for i in range(k+1))/k for k in range(1,K+1))
    # Absolute remainders for log(2), log(1-z), log(1-z-z') and 1/(1-z).
    u,v,r,t=logtail(Q(1,2)),logtail(p),logtail(2*p),p**(K+1)/(1-p)
    eA=(t/2+u)*h
    eD=F[0]*(u+v+t/4)+(t+r)*h**2
    b=(4*(1-beta)-2*(m+u+v))*h-A-eA
    rad=s*(D+eD)
    assert D>0 and rad>0
    scale=10**14
    ceiling=Q(isqrt(rad.numerator*scale**2//rad.denominator)+1,scale)
    assert ceiling**2>rad
    diff=b-ceiling
    ans=diff/(4*(1+weight))
    def down(q):
        return str(Q(q.numerator*scale//q.denominator,scale))
    return dict(alpha=str(alpha),beta=str(beta),K=K,degree=degree,weight=str(weight),
                h=str(h),A=float(A),D=float(D),error_A=float(eA),error_D=float(eD),
                before_root_lower=down(b),root_upper=str(ceiling),gap_lower=down(diff),
                probability_lower=down(ans),valid=diff>0)


def run():
    out=[gap(Q(189,250)),gap(Q(189,250),weight=0),gap(Q(151,200),weight=0),
         gap(Q(757,1000)),gap(Q(7562,10000)),gap(Q(3,4)),gap(Q(4,5),beta=Q(7,10))]
    assert Q(out[0]['gap_lower'])>Q(5,10000)
    assert Q(out[0]['probability_lower'])>Q(8,100000)
    assert [e['valid'] for e in out[:4]]==[True,False,True,False]
    return out


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
