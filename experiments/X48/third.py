"""Independent two-dimensional quadrature. Integrate the third slot by a primitive."""
from fractions import Fraction as Q
from bounds import Audit, K, x22, above, below, cdiv
from boost import consequence
import json


class Primitive:
    """Upper and lower sums for H'=U(x)/x^2. Handle fractional cells exactly."""
    def __init__(self,g):
        self.h=g.h
        self.g=g
        self.lo=[0]*(self.h+1)
        self.hi=[0]*(self.h+1)
        self.U=g.low[1]
        self.V=g.high[1]
        for i in range(self.h,len(self.U)-1):
            self.lo.append(self.lo[-1]+self.U[i]*self.h//(i*(i+1)))
            self.hi.append(self.hi[-1]+cdiv(self.V[i+1]*self.h,i*(i+1)))

    def point(self,x,y,upper):
        j,r=divmod(self.h*x,y)
        assert self.h<=j<len(self.lo)-1
        if upper:return self.hi[j]+cdiv(self.V[j+1]*r,j*x)
        return self.lo[j]+self.U[j]*r//(j*x)

    def diff(self,R,U,e,f):
        # Integrals over [R/f,R/e] and [U/f,U/e], each with a single
        # endpoint subtraction. Allow one unit for each partial left cell.
        return (self.point(R,e,False)-self.point(R,f,False)-
                self.point(U,e,True)+self.point(U,f,True)-2)


def measure(P,n,parts,all_slots):
    # Endpoint coordinates in 1/D. The cap floors below are exact except
    # on the subdivided r interval, where they are used only as lower bounds.
    assert n%1000==0
    unit=192*parts
    D=unit*n
    mu=D*25//128
    def v(t):return min((D+t)//2,(32*D-34*t)//39,(57*D-96*t)//64)
    assert mu*128==D*25
    val=0
    hist={key:[0,0] for key in ('23','13','12','123')}
    chunks=[0]*22
    # In the relevant range v=min((1+t)/2,57/64-3t/2); at i/n
    # and j/n endpoints all branches that win have exact representations.
    for i in range(cdiv(n,12),219*n//1000):
        a,b=unit*i,unit*(i+1)
        B=v(max(a,min(mu,b)))
        assert 2*b<min(v(a),v(b))
        for j in range(80*n//1000,233*n//1000):
            c,d=unit*j,unit*(j+1)
            R=v(a)-a-c
            start=max(D//25,d-a,d-(v(b)-b)//3)
            length=c//2-start
            if length<=0:continue
            w=min(v(c),v(d))
            if w<=d+2*b:w=0
            upper=min(v(a+c),v(b+d))
            if not all_slots and w<=B:continue
            for q in range(parts):
                e=start+q*length//parts
                f=start+(q+1)*length//parts
                if e>=f:continue
                W=w;route='23'
                if all_slots:
                    if upper>W:W=upper;route='123'
                    left=min(v(a+e),v(b+f))
                    if left>W:W=left;route='13'
                    right=min(v(a+c-f),v(b+d-e))
                    if right>W:W=right;route='12'
                if W<=B:continue
                assert a>=d-e and 2*f<=c and b+3*(d-e)<=v(b)
                # g0<=R/r, g1-g0>=(W-B)/r. Then integrate in r.
                z=P.diff(R,R+W-B,e,f)
                if z<=0:continue
                gain=z*D**3//(n*n*b*f*(d-f))
                if gain<=0:continue
                val+=gain
                chunks[100*i//n]+=gain
                hist[route][0]+=1;hist[route][1]+=gain
    assert val==sum(chunks)==sum(z[1] for z in hist.values())
    return dict(n=n,parts=parts,all_slots=all_slots,slots=hist,scale=P.g.unit,
                per_hundredth=chunks,units=val,gain_lower=below(Q(val,P.g.unit)))


def short():
    # WZS Table 1 S2, plus one fixed sub-box with F0(s)=2/s.
    log=x22.log_interval
    a=Q('0.155');mu=Q(25,128);h=Q(1,4)
    cost=4*log(mu*(1-a)/((1-mu)*a))[1]+Q(128,57)*log(h*(57-160*mu)/(mu*(57-160*h)))[1]
    b=Q('.170');c=Q('.187');d=Q('.198');e=Q('.084');f=Q('.093')
    W=Q('.593');B=(1+b)/2;R=(1-a)/2-c
    assert e<f<c/2 and d-e<a and 3*(d-e)<(1-b)/2
    assert W>d+2*b and W>B and W-a-c<=3*e
    for y in (c,d):
        assert W<min((1+y)/2,(32-34*y)/39,Q(57,64)-3*y/2)
    val=8*(W-B)*(b-a)*(d-c)*(f-e)/(b*d*d*R*(W-a-c))
    m=Q('6.951911')/2-cost
    J=Q(3922412181159890582551,26643079332217700352000)  # T11, even moment 10.
    gap=lambda t:m+val-K*(J+log(3*t/(1-t))[1])
    assert gap(Q('.271'))>0
    return dict(marked_cost_upper=above(cost),S4_lower=below(m),box_gain_lower=below(val),
                S4_boosted_lower=below(m+val),A3_upper=above(J),at_270=below(gap(Q('.27'))),
                at_271=below(gap(Q('.271'))),without_box_at_271=below(gap(Q('.271'))-val))


def transition(a,boost,u=Q(199,50)):
    # Integrate the first v(t) branch by the linear sieve ODE. The first
    # cutoff tends to zero after the N-limit, leaving -exp(-gamma).
    g=a.g
    t,mu=1/u,Q(25,128)
    assert Q(1,4)<=t<Q(57,224)
    emax=Q(g.high[1][g.idx(8)],8*g.unit)
    z=4*x22.log_interval(Q(103,50))[0]-emax
    cost=Q(128,57)*x22.log_interval(t*(57-160*mu)/(mu*(57-160*t)))[1]
    m=z-cost+boost
    x=a.shape(u)[1][1]
    def row(b):
        b=Q(b)
        fee=K*(x+x22.log_interval(b*(1-t)/((1-b)*t))[1])
        return dict(beta=str(b),debit_upper=above(fee),G_or_E2_lower=below(m-fee))
    return dict(u=str(u),t=str(t),at_mu_lower=below(z),cost_upper=above(cost),
                base_lower=below(z-cost),all_lower=below(m),A3_upper=above(x),
                rows=[row(b) for b in ('.271','.2714','.2715','.2716','.272')])


def main():
    a=Audit()
    p=Primitive(a.g)
    audits=[measure(p,*args) for args in [(2000,1,False),(4000,4,True),(8000,8,True)]]
    best=Q(audits[-1]['units'],p.g.unit)
    rows=[consequence(a,u,best) for u in ('eq','.27','.271','.2713','.2714','.2715','.272')]
    assert Q(rows[4]['G_or_E2_lower'])>0
    t=transition(a,best)
    assert Q(t['rows'][2]['beta'])==Q('.2715') and Q(t['rows'][2]['G_or_E2_lower'])>0
    assert Q(t['rows'][3]['G_or_E2_lower'])<0 and Q(transition(a,best,Q(4))['rows'][2]['G_or_E2_lower'])<0
    return dict(short=short(),integrated=audits,alternatives=rows,
                transition=t,quarter=transition(a,best,Q(4)))


if __name__=='__main__':
    print(json.dumps(main(),indent=2))
