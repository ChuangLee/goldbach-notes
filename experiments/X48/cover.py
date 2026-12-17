"""Directed lower and upper screens on 5..12 and the X28 reflected identity."""
from fractions import Fraction as Q
from math import factorial
import json
from bounds import Audit,above,below,cdiv


def enc(p): return [below(p[0]),above(p[1])]


class Screens:
    def __init__(self,a):
        self.a=a
        h=a.h
        g=a.g
        self.upper_lo=[0]*(12*h+1)
        self.upper_hi=[0]*(12*h+1)
        for i in range(12*h-1,5*h-1,-1):
            u=min(32*(i-h),57*i-160*h)
            v=min(32*(i+1-h),57*(i+1)-160*h)
            self.upper_lo[i]=self.upper_lo[i+1]+g.low[0][u//64]*64//v
            self.upper_hi[i]=self.upper_hi[i+1]+cdiv(g.high[0][cdiv(v,64)]*64,u)

    def screen(self,k,start=12):
        # Upper envelopes are bracketed as analytic quantities, not actual counts.
        assert 5<=k<=start<=12
        g=self.a.g
        i,j,z=g.idx(k),g.idx(start),g.idx(Q(start)/2)
        b0=Q(2*g.low[1][z]-self.upper_hi[i]+self.upper_hi[j],g.unit)
        b1=Q(2*g.high[1][z]-self.upper_lo[i]+self.upper_lo[j],g.unit)
        return self.a.mass(k,start),(b0,b1),tuple(t-1 for t in g.mass(k))

    def case(self,i,j,theta,start=12):
        i,j,theta=Q(i),Q(j),Q(theta)
        (a,A),(b,B),(r,R)=self.screen(i,start)
        (c,C),(d,D),(s,S)=self.screen(j,start)
        # No comparisons made with an upper bound on the unknown denominator.
        cost=D*R-a
        low=c*r-B
        assert cost>low>0
        limit=cost/(c+cost)
        p0=r/(1+r)
        def gain(t):return t*c-(1-t)*cost
        # W2(t=1), T = r*s - (1-rho(i-1))*(1-rho(j-1)),
        # V=T+z_j-rho(j-1); use rho(n) <= 1/n!.
        ri=Q(1,factorial(int(i)-1))
        rj=Q(1,factorial(int(j)-1))
        T=R*S-(1-ri)*(1-rj)
        w2=T/(T+1+s-rj)
        assert w2<p0
        return dict(i=str(i),j=str(j),theta=str(theta),start=str(start),
                    L_i=enc((a,A)),U_i=enc((b,B)),r_i=enc((r,R)),
                    L_j=enc((c,C)),U_j=enc((d,D)),r_j=enc((s,S)),
                    conditional_cost_upper=above(cost),
                    ratio_lower=below(low/(low+D)),sparse_ratio_upper=above(limit),
                    sparse_over_independent_upper=above(limit/p0),
                    independent_ratio_lower=below(p0),W2_upper=above(w2),
                    G_lower=below(gain(theta)),
                    G_at_8_9_relative_lower=below(gain(Q(8,9)*p0)),
                    pure_T_over_product_needed=above(cost/(r*s)),
                    pure_12_13_G_lower=below(Q(12,13)*r*s-cost))

    def extremal(self,high=True):
        # Use the exact grid-relaxation endpoints as rationals, then check
        # all 6 marginal strips, including those omitted from the argument.
        (a,A),(b,B),(r,R)=self.screen(5)
        (c,C),(d,D),(s,S)=self.screen(7)
        if high:
            m,n=R,S
            x,y=a,c
            ab=Q(3,2);bb=Q(5,4)
            aa=D*m-x-ab
        else:
            m,n=r,s
            x,y=B,D
            ab=Q(9,4);bb=Q(8,5)
            aa=c*m-x-ab
        M=[[Q(0),x,y-x],[x,aa,ab],[y-x,ab,bb]]
        assert min(min(row) for row in M)>=0
        for row,f in zip(M,[Q(1),m,n-m]):
            assert a*f<=sum(row[:2])<=B*f
            assert c*f<=sum(row)<=D*f
        T=aa+ab
        v=T/(T+y)
        assert v==((D*m-a)/(D*m-a+c) if high else (c*m-B)/(c*m-B+D))
        return dict(grid_mass=[str(m),str(n)],matrix=[[str(z) for z in row] for row in M],
                    exact_ratio=str(v),ratio=enc((v,v)))

    def shell(self,low,high,s,alpha=Q(6,5)):
        from bounds import K,x22
        g=self.a.g
        low=Q(low);high=Q(high);alpha=Q(alpha)
        assert high<Q(1,2) and 1/low<high and (Q(1,2)-1/low)/s < 1/low
        ell=x22.log_interval((1-high)/high)
        T=2*x22.log_interval(high*(low/2-1)/(Q(1,2)-high))[1]
        h=g.mass(low)[1]-1-ell[0]
        a=Q(g.low[0][g.idx(s)],g.unit)
        b=Q(g.high[1][g.idx(s)],g.unit)
        charge=(b/a)*alpha*h/(1+(alpha-1)*h/(a*T))
        usable=self.a.mass(low)[0]-K*ell[1]
        return dict(k=str(low),beta=str(high),s=s,alpha=str(alpha),
                    H_upper=above(h),marked_lower=below(usable),
                    charge_upper=above(charge),gap_lower=below(usable-charge),
                    critical_ratio_lower=below(usable*(a*T-h)/(h*(b*T-usable))))

    def result(self):
        cases=[self.case(*p) for p in [(5,7,'4/7'),(5,8,'29/50'),(6,8,'13/20'),
                    (5,7,'4/7',10),
                    (5,7,'4/7',9),(6,7,'5/8')]]
        # Compare identical parameters and switch only the analytic input.
        r=self.a.g.mass(5)[1]-1
        after=self.screen(7)[0][0]*Q(4,7)
        cost=Q(3,7)*(self.screen(7)[1][1]*r-self.screen(5)[0][0])
        assert after-cost>Q(16,1000)
        x,y=self.a.g.sieve(5)[0],self.a.g.sieve(7)
        bv=(4*y[0]-3*(y[1]*r-x))/7
        assert bv<0
        return dict(cases=cases,grid_relaxation=dict(upper=self.extremal(True),
                     lower=self.extremal(False)),BV_alone_G_lower=below(bv),
                     shells=[self.shell(*p) for p in [(8,'99/200',6),
                        ('13/2','499/1000',6),('13/2','499/1000',6,'4/3')]])


if __name__=='__main__':
    print(json.dumps(Screens(Audit()).result(),indent=2))
