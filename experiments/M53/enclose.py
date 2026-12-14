"""Finite inequalities of the joint repair. Only integer operations decide a bound."""
from math import comb, factorial
from fractions import Fraction as Q

S = 10**12       # fixed point
B = 4096         # A_k argument grid
V = 256          # tagged v grid
T = 96           # full t width split into T equal parts
E0 = 135335283236
E1 = E0+1


def ceildiv(n,d):
    return -(-n//d)


def table():
    """Enclose A_k by monotone numerators and denominators in its delay equation."""
    top = 16*B
    base = [0]*B+[S]*(top+1-B)
    lo, hi = [None,base], [None,base]
    for k in range(2,17):
        a,b = [0]*(top+1), [0]*(top+1)
        for i in range((k-1)*B,top-B):
            a[i+B+1] = a[i+B]+lo[-1][i]//(i+1)
            b[i+B+1] = b[i+B]+ceildiv(hi[-1][i+1],i)
        lo.append(a)
        hi.append(b)
    return lo,hi


def coeff(k):
    """(m_k-1) / exp(-2)."""
    return sum(Q((-1)**k*comb(k-2,i)*(-2)**i,factorial(i)) for i in range(k-1))


def linear(lo,hi,ia,ib,offset):
    """Enclose sum_j (m_(j+offset)-1) A_j(x) on [ia/B, ib/B]."""
    a,b = 0,0
    for j in range(max(1,2-offset),ib//B+1):
        q = coeff(j+offset)
        d = S*q.denominator
        x = lo[j][ia]*q.numerator*E0
        y = hi[j][ib]*q.numerator*E1
        a += min(x,y)//d
        b += ceildiv(max(x,y),d)
    return a,b


def log_floor(n,d):
    """2 atanh((n-d)/(n+d)), first three terms, scaled by S."""
    assert n>=d>0
    z=(n-d)*S//(n+d)
    z2=z*z//S
    z3=z2*z//S
    z5=z3*z2//S
    return 2*(z+z3//3+z5//5)


def certify():
    assert B%(4*V)==0
    e = sum(Q((-2)**i,factorial(i)) for i in range(25))
    assert E0 < (e-Q(2**25,factorial(25)))*S < e*S < E1
    assert log_floor(5,3)>5108*S//10000
    lo,hi = table()
    def A(t,i,start=1,step=1):
        return sum(t[k][i] for k in range(start,17,step))
    # s*exp(-gamma)*F(s), extended by 2 for s<1.
    def up(i):return 2*(S+A(lo,i,3,2))
    # At double marks c >= 4, so v/4 is always the strictest sieve parameter.
    pair=[]
    for j in range(V,16*V):
        ia,ib=j*(B//V),(j+1)*(B//V)
        pair.append((min(4*up(ia//4)-A(hi,ib), A(lo,ia)-8*A(hi,ib//4,2,2))-E1,j))
    assert min(pair)[0]>0, min(pair)
    # t in [i/D,(i+1)/D]. Only a lower estimate for the removable mass is used.
    D=12*T
    P=[linear(lo,hi,j*(B//V),(j+1)*(B//V),1)[1] for j in range(12*V)]
    total=[A(hi,(j+1)*(B//V)) for j in range(12*V)]
    weakest=(100*S,0,0)
    endpoint=100*S
    for i in range(2*T,3*T):
        ia,ib=(D-i-1)*B//(i+1),ceildiv((D-i)*B,i)
        Z=S-linear(lo,hi,ia+B,ib+B,0)[0]
        pmin=linear(lo,hi,ia,ib,1)[0]
        assert pmin>0
        logpart=log_floor(D-(i+1),3*(i+1))
        extra=ceildiv((Z-logpart*pmin//S)*10000,5108)
        assert extra>0
        # c=(1-t)/(.5-t) grows with t
        cnum, cden=D-i, D//2-i
        R=0
        for j in range(V,12*V):
            si=j*(B//V)*(D//2-i-1)//(D-i-1)
            ceiling=cnum*up(si)//cden
            margin=ceiling-total[j]-extra-P[j]+R
            weakest=min(weakest,(margin,i,j))
            if j*D<6*V*(D-i):
                continue
            # u in [j/V,(j+1)/V]. b0=(1-t)(1-1/u) in [b_lo,b_hi].
            # L1=log((u-2)/(6*b0-1)), L2=log(4*b0-1).
            n=(j-2*V)*D*(j+1)
            d=V*(6*(D-i)*(j+1-V)-D*(j+1))
            L=log_floor(n,d) if n>=d else 0
            if j*D>=8*V*(D-i):
                L+=log_floor(4*(D-i-1)*(j-V)-D*j,D*j)
            R+=(S+E0+(S-E1)*L//S)//(j+1-V)
        endpoint=min(endpoint,R-extra-P[-1])
    assert weakest[0]>0 and endpoint>0,(weakest,endpoint)
    return dict(arithmetic='integer outer bounds',scale=S,reference_bins=B,t_bins=T,
                quotient_bins_per_unit=V, single_cells=11*V*T, double_cells=15*V,
                single_slack=weakest[0]/S,t_left=weakest[1]/D,v_left=weakest[2]/V,
                crossed_by_12=endpoint/S,double_slack=min(pair)[0]/S)


if __name__=='__main__':
    import json
    print(json.dumps(certify(),indent=2))
