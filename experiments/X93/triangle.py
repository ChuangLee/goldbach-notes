"""KUZ plus FACTOR: O(n) integer enclosure of the exact two-piece integral."""
import json
import sys
S=1 << 78
B=18

def ceil(a,b):return (a+b-1)//b

def logbox(p,q):
    # log(p/q)=2(sum_j u^(2j+1)/(2j+1)), 0<=u=(p-q)/(p+q)<=1/5
    a=p-q
    b=p+q
    assert 0<=5*a<=b
    l=S*a//b
    h=ceil(S*a,b)
    lo=hi=0
    aa=a*a
    bb=b*b
    for j in range(B):
        lo+=l//(2*j+1)
        hi+=ceil(h,2*j+1)
        l=l*aa//bb
        h=ceil(h*aa,bb)
    hi+=ceil(h*bb,(2*B+1)*(bb-aa))
    return 2*lo,2*hi

def node(x,D):
    p,q=(2*D-x,2*D-3*x) if 7*x<=2*D else (D-2*x,x)
    lo,hi=logbox(p,q)
    # value at x/D including cell width 1/D
    v=x*(D-x)
    return lo*D//v,ceil(hi*D,v)

def enclosure(n):
    assert n>0 and n%7==0
    D=6*n
    # Piecewise linear upper and lower nodes. A has norm <=4
    # and |A''|<=1600 on each smooth piece. Thus the interpolant
    # through exact nodes errs by <= 200/D^2, and so does either
    # factor, before outward rounding. The triangle has area 1/72.
    def exact_linear(side):
        value=tail=0
        vals=[node(x,D)[side] for x in range(n,2*n+1)]
        for i in range(n):
            l,r=vals[i],vals[i+1]
            j=n-i-1
            p,q=vals[j],vals[j+1]
            value+=6*(l+r)*tail + l*p + 3*(l*q+r*p) + 5*r*q
            tail+=p+q
        return value
    # node() already includes one factor of cell width 1/D.
    scale=24*S*S
    err=ceil(scale*1600,72*D*D)
    low=exact_linear(0)-err
    high=exact_linear(1)+err
    lower=low*10**12//scale
    upper=ceil(high*10**12,scale)
    return dict(n=n,denominator=str(scale),lower=str(low),upper=str(high),
                mass_lower_1e12=lower,mass_upper_1e12=upper,positive_lower_1e12=10**12-4*upper)

if __name__=="__main__":
    for n in map(int,sys.argv[1:] or [700,7000,70000]):
        print(json.dumps(enclosure(n),separators=(',',':')),flush=True)
