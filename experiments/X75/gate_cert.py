"""只用整数与有理数检验 GATE 的三层非负反例。"""
from pathlib import Path
from fractions import Fraction as Q
from math import pi
import json,sys,hashlib

ROOT=Path(__file__).resolve().parent
N=10000
D=4840
T=N-2*D
S=10**19
J=105

def ceil(a,b):return -((-a)//b)
def logbounds(i):
    if i<=T:return 0,0
    # log(D/(N-D-i))=2 atanh((i-T)/(N-i))
    num=i-T
    den=N-i
    assert 0<num<den and num*8<=den*7+80
    a=S*num//den
    b=ceil(S*num,den)
    lo=hi=0
    for j in range(J):
        lo+=2*a//(2*j+1)
        hi+=ceil(2*b,2*j+1)
        a=a*num*num//(den*den)
        b=ceil(b*num*num,den*den)
    hi+=ceil(2*b*den**2,(2*J+1)*(den**2-num**2))
    assert hi-lo<10**10
    return lo,hi
def step(x,r=10**9,up=False):
    a=x.numerator*r
    return (ceil(a,x.denominator) if up else a//x.denominator)/r
def run():
    assert 2*D<N<3*D and (N-D)*33>17*N
    L=[logbounds(i) for i in range(D+1)]
    # M = 1/3 int_T^D log(D/(1-D-t))/(t(1-t))dt
    m0=sum(L[i][0]*N//(3*(i+1)*(N-i-1)) for i in range(T,D))
    m1=sum(ceil(L[i+1][1]*N,3*i*(N-i)) for i in range(T,D))
    assert m0*100>58*S and m1*100<59*S
    assert 0<S<2*m0
    c=Q(27,5)
    bounds=[]
    for i in range(D):
        w=[Q(t*(N-t),N*N) for t in [i,i+1]]
        x=[1-Q(2*t*t,D*D) for t in [i,i+1]]
        products=[c*r*v for r in w for v in x]
        lo=Q(L[i][0],2*m1)+min(products)
        hi=Q(L[i+1][1],2*m0)+max(products)
        assert 0<=lo<=hi<Q(99,100), (i,float(lo),float(hi))
        bounds.append((lo,hi))
    z,j=max((v[1],i) for i,v in enumerate(bounds))
    assert c/8<1
    out=dict(grid=N,cut=D,t0=T,scale=S,terms=J,
             nu_balanced=[step(Q(m0,S)),step(Q(m1,S),up=True)],
             h3_balanced=[step(Q(S,2*m1)),step(Q(S,2*m0),up=True)],
             h3_unbalanced_max=float(c/8),
             h2_upper=step(z,up=True),h2_upper_cell=j,
             h2_lower=step(min(q[0] for q in bounds)),
             grid_digest=hashlib.sha256(repr(L).encode()).hexdigest(),
             blocked_three_mass=round(pi**4/144-1/4,10))
    return out
if __name__=='__main__':
    q=run()
    p=ROOT/'gate_cert.json'
    if '--verify' in sys.argv:
        assert q==json.loads(p.read_text())
    else:p.write_text(json.dumps(q,indent=2)+'\n')
    print(json.dumps(q,indent=2))
