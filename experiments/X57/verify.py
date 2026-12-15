"""Independent rational certificate for the two classes of projectors."""
from fractions import Fraction as Q
from math import comb,isqrt
import json,sys
from pathlib import Path
def product(x,y):
    z=[Q(0)]*(len(x)+len(y)-1)
    for i,a in enumerate(x):
        for j,b in enumerate(y):z[i+j]+=a*b
    return z
def verify(alpha=Q(757,1000),A=(100,15,55,15,0,0,65),B=(0,-25,-35,0,-20),K=50):
    p=1-alpha
    a=[Q(x,100) for x in A]; b=[Q(x,1000) for x in B]
    assert Q(3,4)<=alpha<1 and b[0]==0 and all(x>=0 for x in a) and all(x<=0 for x in b)
    def moments(x):
        return [p**(k+1)*sum(v/((k+1)*comb(i+k+1,i)) for i,v in enumerate(x)) for k in range(K+2)]
    v=moments(a);s=moments(product(a,a));f=moments(b);f2=moments(product(b,b));vf=moments(product(a,b))
    df=[b[i]*i/p for i in range(1,len(b))]
    T=moments(product(df,df))[1]
    h=v[0]
    def neglog(x):return sum(x**i/i for i in range(1,K+1))
    def tail(x):return x**(K+1)/(1-x)
    def R(z):return sum(z[:K+1])
    log2=neglog(Q(1,2)); m=log2-neglog(p)
    mu=R(v)/2-h*log2-R(f)
    D=(1-log2)*(s[0]-s[1])-R(s)/4+sum((s[i]-s[i+1])/i for i in range(1,K+1))
    D+=-h*h+h*R(v)-sum(sum(comb(i,j)*v[j]*v[i-j] for j in range(i+1))/i for i in range(1,K+1))
    D+=T-R(f2)+R(vf)-2*h*R(f)
    l2=tail(Q(1,2));l1=tail(p);l12=tail(2*p)
    emu=h*l2+l1*(h/2-f[0])
    eD=(l2+l1+l1/4)*s[0]+(l1+l12)*h*h+l1*(f2[0]-vf[0]-2*h*f[0])
    g=(4*p-2*(m+l1+l2))*h-mu-emu
    rad=(1-log2)*(D+eD)
    scale=10**16
    def down(x):return Q(x.numerator*scale//x.denominator,scale)
    root=Q(isqrt(rad.numerator*scale**2//rad.denominator)+1,scale)
    assert rad>0 and root**2>rad
    return dict(alpha=str(alpha),phi=A,f=B,K=K,projected_mean=float(h),
                smooth_mean=float(mu),smooth_square=float(D),error_mean=float(emu),error_square=float(eD),
                norm_Af=float(T),before_root_lower=str(down(g)),root_upper=str(root),
                gap_lower=str(down(g-root)),probability_lower=str(down((g-root)/(4*sum(a)))),gap=float(g-root))
def run():
    rows=[verify(),verify(B=(0,)),verify(Q(7571,10000)),verify(Q(756,1000),A=(100,0,0,80),B=(0,))]
    assert Q(rows[0]['gap_lower'])>Q(15,100000)
    assert Q(rows[0]['probability_lower'])>Q(15,1000000)
    assert rows[1]['gap']<0 and rows[2]['gap']<0 and rows[3]['gap']>.0005
    return rows
if __name__=='__main__':
    t=json.dumps(run(),indent=2)+'\n'
    p=Path(__file__).with_name('verify.json')
    if '--verify' in sys.argv:assert p.read_text()==t
    else:p.write_text(t)
    print(t)
