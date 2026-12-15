"""X51. Independent two-sided price for the X50 anchored linear weight.
Only the Python standard library is used. No files are written.
"""
from fractions import Fraction as F
from math import isqrt
from functools import lru_cache
import json

SCALE = 10**24
DEGREE = 114
PANELS = 36
U = F(3) + F(isqrt(8*SCALE**2), SCALE)   # lower endpoint of 3 + 2 sqrt(2)
assert (U-3)**2 <= 8 < (U-3+F(1,SCALE))**2


def coeffs():
    # D_m(m+s)=P_m(s/(1+s))/(m+s), P_1=1.
    prev = [F(1)]+[F(0)]*DEGREE
    out = {1:[SCALE]}
    for m in range(2,6):
        r = F(m-2,m-1)
        h = [1-r**(i+1) for i in range(DEGREE)]
        cur = [F(0)]+[sum(prev[i]*h[j-i] for i in range(j+1))/(j+1)
                      for j in range(DEGREE)]
        assert all(0<=v<=1 for v in cur)
        out[m] = [int(v*SCALE) for v in reversed(cur)]
        prev = cur
    return out


COEFFS = coeffs()
assert 3*F(2,3)**(DEGREE+1) + F(7,SCALE) < F(1,10**18)


@lru_cache(maxsize=8192)
def D(m,u):
    # Integer floor at every step. The total pointwise shortfall is < 10^-18.
    assert 0<=u-m<2
    top,bot = u.numerator,u.denominator
    x = top-m*bot
    y = x+bot
    acc = 0
    for c in COEFFS[m]:
        acc = c+acc*x//y
    return acc*bot//top


def density7():
    w = (41,216,27,272,27,216,41)
    assert all(sum(a*F(i,6)**j for i,a in enumerate(w))==F(840,j+1) for j in range(8))
    return w


def nodes(a,b,n):
    w = density7()
    assert b-a<=F(n,PANELS)
    return [(a+(b-a)*F(i,6*n), w[i%6] if i%6 or i==0 or i==6*n else w[0]*2)
            for i in range(6*n+1)]


def certificate():
    values = {}
    for m in (4,5):
        n = PANELS*(6-m)
        total = 0
        for u,w in nodes(F(m),U,n):
            a = 16*u/(u+1)**2*(m-1-2*u/(u-1))
            total += w*int(a*D(m,u))
        values["base"+str(m+1)] = (U-m)*total/(840*n*SCALE)
    v_list = nodes(F(0),F(1),PANELS)
    totals = [0,0,0]
    for u,wu in nodes(F(5),U,PANELS):
        s = u-5
        a = 16*u/(u+1)**2*s**2/(2*(u-1))
        for v,wv in v_list:
            b = 2+s*v/2
            c = 3+s*(1-v/2)
            d = (u-1+s*v)/2
            e = 3+s*(1-v)/2
            P,Q = a*v,a*(1-v)
            d2 = D(2,b)
            encoded = (int(P*D(1,d)*D(3,e)/SCALE),
                       int(Q*d2*D(2,c)/SCALE),
                       int(Q*d2*D(3,c)/SCALE))
            for j,r in enumerate(encoded):
                totals[j] += wu*wv*r
    for k,total in zip(("long5","pair5","pair6"),totals):
        values[k] = (U-5)*total/((840*PANELS)**2*SCALE)
    c5 = values["base5"]+values["long5"]-values["pair5"]
    c6 = values["base6"]-values["pair6"]
    # One variable at a time, disks of radius 1/2 about real panel centers.
    # Supremum 400. Each integrand has error <=4 times its Taylor tail,
    # accounting for both integral and rule, and area or two variables.
    err = 4*400*F(1,PANELS)**8/(1-F(1,PANELS))+F(1,10**12)
    def bounds(z,error):
        units = 10**12
        return [int((z-error)*units),int((z+error)*units)+1]
    combined = bounds(c5+c6,5*err)
    assert combined[1]<6926000000
    return dict(units="1e-12",panels_per_unit=PANELS,degree=DEGREE,
                integrals={k:bounds(v,err) for k,v in values.items()},
                charge5=bounds(c5,3*err), charge6=bounds(c6,2*err), total=combined)



def shape(y):
    # Lengths need not be integral here. These tests use integer units for the full simplex.
    n,x = sum(y),y[0]
    r = y[1:]
    a,S = n-2*x,n-x
    j = 4*x*S
    C = [a]
    for z in r:
        C.append(-max(0,a-2*z))
    for i,z in enumerate(r):
        C.extend(max(0,a-2*(z+t)) for t in r[:i])
    h = j if len(y)==2 else (8*x*r[0]-2*max(0,n-2*r[1])**2 if len(y)==3 else 0)
    visible = [z for z in r if 2*z<a]
    vis = j if not visible else 8*x*visible[0] if len(visible)==1 else 0
    L = j-4*x*sum(min(z,S-2*z) for z in visible)
    sharpL = L if 5*x<n else j-4*x*sum(S-2*z for z in visible)
    V = j-2*x*sum(min(S,2*S-4*z) for z in visible)
    assert min(3*r[0],3*x)*2>a
    assert (len(visible)>=2)==(len(y)>=4)
    assert vis>=h and j*sum(v**3 for v in C)>=h*a**3
    assert L>=sharpL>=h
    if len(y)==6:
        assert L==0
    if len(y)<=4:
        assert j*sum(C)>=h*a and V>=h
    else:
        assert sum(C)<0 and V<0
    return len(y)


def witnesses():
    def part(total,n,lo):
        if n==1:
            if total>=lo:
                yield (total,)
        else:
            for x in range(lo,total//n+1):
                for r in part(total-x,n-1,x):
                    yield (x,)+r
    counts = [0]*7
    for n in range(3,85):
        for x in range(1,(n+1)//2):
            if 2*(n-2*x)**2>=n*n:
                continue
            for m in range(1,6):
                for r in part(n-x,m,x+1):
                    counts[shape((x,)+r)] += 1
    from math import log
    from itertools import combinations
    def prime(k):
        return k>=2 and all(k%j for j in range(2,isqrt(k)+1))
    def prod(a):
        p = 1
        for v in a:
            p *= v
        return p
    factors = [3,5,7,11,109,113]
    n,p = prod(factors),4742047
    N = n+p
    assert all(map(prime,factors+[p])) and N<4*p and 3*p<=N and N%2==0
    assert [q for q in factors if 2*(log(n)-2*log(q))**2<log(n)**2]==factors[-2:]
    rows = []
    for q in factors[-2:]:
        vals = [(prod(d),(-1)**i) for i in range(len(factors))
                for d in combinations([v for v in factors if v!=q],i) if (q*prod(d))**2<n]
        assert sum(t for d,t in vals)==0
        assert prod(d for d,t in vals if t==1)==9*prod(d for d,t in vals if t==-1)
        x = log(q)/log(n)
        c = -2*log(9)/log(n)
        rows.append(dict(q=q,terms=vals,J1=4*x*(1-x)*c/(1-2*x)))
    return dict(integer_shapes_2_to_6=counts[2:],max_total=84,
                drop_minimum=dict(N=N,n=n,p=p,factors=factors,rows=rows,
                                  actual_right=0,unanchored=sum(row["J1"] for row in rows)))


def model(order):
    # Floating diagnostic, independent of the rigorous price above.
    from math import sqrt,cos,pi,log
    def nodes_gauss(n):
        def eval_poly(x):
            a,b = 1.,x
            for j in range(2,n+1):
                a,b = b,((2*j-1)*x*b-(j-1)*a)/j
            return b,n*(a-x*b)/(1-x*x)
        for j in range(1,n+1):
            x = cos(pi*(j-.25)/(n+.5))
            for _ in range(10):
                p,dp = eval_poly(x)
                if abs(p/dp)<1e-16:
                    break
                x -= p/dp
            yield (x+1)/2,1/((1-x*x)*dp**2)
    nodes = list(nodes_gauss(order))
    def quad(fn,a,b):
        if b<=a:
            return 0.
        return (b-a)*sum(w*fn(a+(b-a)*t) for t,w in nodes)
    def mass(m,u):
        if u<m:
            return 0.
        if m==1:
            return 1/u
        if m==2:
            return log(u-1)/u
        return quad(lambda t:mass(m-1,t),m-1,u-1)/u
    def layer(m,x):
        S,a = 1-x,.5-x
        def B(j,s):
            return mass(j,s/x)/x
        total = B(m,S)
        def avg(v,knots=(),i=1):
            if m<=i:
                return 0.
            lo,hi = i*x,min(a,S-(m-i)*x)
            if lo>=hi:
                return 0.
            K = [lo]+sorted(p for p in knots if lo<p<hi)+[hi]
            return sum(quad(lambda y:B(i,y)*B(m-i,S-y)*v(y),l,r) for l,r in zip(K,K[1:]))
        j1 = total-avg(lambda y:1-y/a)+avg(lambda y:1-y/a,i=2)
        j3 = total-avg(lambda y:(1-y/a)**3)+avg(lambda y:(1-y/a)**3,i=2)
        mid = avg(lambda y:1-2*y/S)
        vis = total if m==1 else (total-mid if m==2 else 0.)
        base = total-avg(lambda y:min(y/S,1-2*y/S),[S/3])
        refined = total-mid if x>.2 else base
        half = total-avg(lambda y:min(.5,1-2*y/S),[S/4])
        h = 4. if m==1 else 0.
        if m==2:
            v = lambda y:(8-2*max(0.,2*(x+y)-1)**2/(x*y))/(S-y)
            h = quad(v,x,max(x,a))+quad(v,max(x,a),S/2)
        return [h]+[4*S*z for z in (total,j1,j3,vis,base,refined,half)]
    cuts = [(1-1/sqrt(2))/2,3/19,1/6,2/11,.2,.25,1/3,.5]
    rows = []
    for m in range(1,6):
        vals = [0.]*8
        for a,b in zip(cuts,cuts[1:]):
            if a>=1/(m+1):
                continue
            for t,w in nodes:
                vals = [u+(b-a)*w*v for u,v in zip(vals,layer(m,a+(b-a)*t))]
        rows.append(vals)
    all_rows = [sum(y) for y in zip(*rows)]
    even_rows = [2*sum(y[::2]) for y in zip(*rows)]
    return dict(names=["h","B","J1","J3","visible","L","Lprime","half"],
                ordinary_2_to_6=rows,ordinary=all_rows,MF1=even_rows,
                J1_charge=-4*(rows[3][2]+rows[4][2]),
                half_charge=-4*(rows[3][7]+rows[4][7]))


def run():
    box = certificate()
    q,r = model(12),model(18)
    assert max(abs(a-b) for row,s in zip(q["ordinary_2_to_6"],r["ordinary_2_to_6"])
               for a,b in zip(row,s)) < 1e-10
    assert box["total"][0] <= r["J1_charge"]*10**12 <= box["total"][1]
    return dict(price=box, tests=witnesses(),diagnostic_18=r)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    print(json.dumps(run(),indent=2))
