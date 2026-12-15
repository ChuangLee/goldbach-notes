"""X50. Upper sums in units of 10^-22. Integer operations only."""
import json
from math import factorial

D = 10**22
PI = 31415926535897932384626  # floor(pi*D)
LOG2 = 6931471805599453094172  # floor(log(2)*D)


def up(a,b):
    return -(-a//b)


def atan_lower(a,b,alternating=True):
    """For 0<=a/b<=1/2, atan or atanh bounds, multiplied by D."""
    assert 0 <= 2*a <= b
    z = a*D//b
    z2 = z*z//D
    s = 0
    for i in range(36):
        p = z//(2*i+1)
        s += -p if alternating and i%2 else p
        z = z*z2//D
    # |power error|<5 units by induction; rounding each quotient adds <1.
    # geometric tail <= D/(2^73*73*(1-1/4)) < 1.
    return s-220


def log_hi(a,b):
    assert a>=b>0
    n = a.bit_length()-b.bit_length()
    if a < b<<n:
        n -= 1
    b <<= n
    return n*(LOG2+1)+2*(atan_lower(a-b,a+b,False)+440)


def atan_hi(t):
    a,b = min(t,D),max(t,D)
    if a*2 <= b:
        x = atan_lower(a,b)
    else:
        x = PI//4-(atan_lower(b-a,b+a)+440)
    return (PI+2)//2-x if t>D else x+444


def envelope(t,J=20):
    # A=4/pi sum_j log(1+4j^2 t^2)/(4j^2-1); t here is in D units.
    s = 0
    for j in range(1,J+1):
        w = log_hi(D*D+4*(j*t)**2,D*D)
        s += up(w,4*j*j-1)
    s += up(w,4*J+2)+up(D,2*J-1)
    return min(2*t,up(4*D*s, PI))


def series(z,k0,stride):
    """Upper bound on sum z^k/k! starting at k0, z given in D units."""
    x=up(z**k0, D**(k0-1)*factorial(k0))
    s=0
    k=k0
    while True:
        if x<=2 and 2*z <= (k+1)*D:
            return s+2*x
        s+=x
        for _ in range(stride):
            k+=1
            x=up(x*z,k*D)


def bound(step=256,J=20):
    # pi and log 2 brackets checked in verify() at higher precision.
    rows={2:[0,0],3:[0,0]}
    left=D//32
    pieces=0
    while left<D*2**40:
        right=min(D*2**40, left+left//step)
        A=envelope(right,J)
        B=min(A,2*atan_hi(right))
        for r,totals in rows.items():
            k0=r+5
            for i,partial in enumerate([series(A,k0,2),series(B,k0,4)]):
                totals[i]+=up(partial*D**(r+1)*(right**r-left**r), PI*(left*right)**r)
        pieces+=1
        left=right
    out={}
    for r,(ab,sgn) in rows.items():
        # t < 1/32: full series <= 2(2t)^k0/k0!
        k=r+5
        lo=up(2*r*2**k*D**2,PI*factorial(k)*(k-r)*32**(k-r))
        # t >= 2^40: exp(A) <= exp(2)*t^(13/10) < 8*t^(13/10).
        hi=up(80*r*D**2,PI*(10*r-13)*2**(40*r-52))
        cost=2*(ab+sgn+2*(lo+hi))
        out[r]={'k0':k,'absolute':ab,'signed_majorant':sgn,'low':lo,'high':hi,
                'capacity_4_positive':cost,'forced_lower':2*r*D-cost}
        assert cost < {2:512511,3:34379}[r]*D//10**6
    return dict(scale=D,steps=pieces,step_den=step,J=J,by_degree=out)


def verify():
    from fractions import Fraction as Q
    def ar(q,alt):
        return sum((Q(alt**i,q**(2*i+1)*(2*i+1)) for i in range(48)),Q())
    for x,n in ((16*ar(5,-1)-4*ar(239,-1),PI),(2*ar(3,1),LOG2)):
        assert n < x*D-Q(1,10**18) < x*D+Q(1,10**18) < n+1


if __name__=="__main__":
    verify()
    print(json.dumps(bound(),indent=2))
