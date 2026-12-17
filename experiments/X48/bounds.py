"""Directed integer enclosures. WZS 3.12, 4.1 and the linear sieve are inputs."""
from fractions import Fraction as Q
import importlib.util
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
K = Q('6.78273257') / 2
D = 10**9


def module(name, source):
    spec = importlib.util.spec_from_file_location(name, ROOT / source)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


x28 = module('x28limits', 'experiments/X28/limits.py')
x22 = module('x22shell', 'x/rev/gen/X22/shell.py')


def lo(x):
    return Q(x*D//1, D)


def hi(x):
    return -lo(-x)


def fmt(x):
    assert (x*D).denominator == 1
    n = int(x*D)
    return ('-' if n<0 else '') + '%d.%09d' % divmod(abs(n), D)


def below(x):
    return fmt(lo(x))


def above(x):
    return fmt(hi(x))


def cdiv(n,d):
    return -(-n//d)


class Audit:
    def __init__(self, h=24000):
        assert h%2400==0
        self.g = g = x28.Grid(h)
        self.h, self.scale = h, g.unit
        # A_k'(u)=A_{k-1}(u-1)/(u-1), A_1=1 on [1,infty).
        # Integer endpoints bracket both factors independently. Keep scale g.unit.
        past = [[0]*h+[g.unit]*(4*h+1) for _ in range(2)]
        self.layers = []
        for k in range(2,5):
            L, U = [0]*(k*h+1), [0]*(k*h+1)
            for i in range(k*h,5*h):
                j=i-h
                L.append(L[-1]+past[0][j]//(j+1))
                U.append(U[-1]+cdiv(past[1][j+1],j))
            self.layers.append((L,U))
            past = L,U
        # t=log q/log N, w=1/t. g(w)=(T(t)-t)/t.
        # g(w)=min((w-1)/2,57w/64-5/2); it increases on [4,12].
        # Integral of U(g)/g dw from u to 12. Independent endpoint bounds.
        self.cost_hi=[0]*(12*h+1)
        self.cost_lo=[0]*(12*h+1)
        def point(i):
            return min(32*(i-h),57*i-160*h)  # 64*h*g(i/h)
        for i in range(12*h-1,4*h-1,-1):
            a,b=point(i),point(i+1)
            assert 64*h<a<b
            self.cost_hi[i]=self.cost_hi[i+1]+cdiv(g.high[1][cdiv(b,64)]*64,a)
            self.cost_lo[i]=self.cost_lo[i+1]+g.low[1][a//64]*64//b

    def mass(self, u, a=12):
        u=Q(u)
        assert 4<=u<=a<=12
        i,j=self.g.idx(u),self.g.idx(a)
        z=self.g.idx(Q(a)/2)
        m=Q(2*self.g.low[0][z]-self.cost_hi[i]+self.cost_hi[j],self.scale)
        top=Q(2*self.g.high[0][z]-self.cost_lo[i]+self.cost_lo[j],self.scale)
        return m,top  # bracket the lower-sieve expression, not the exact count

    def shape(self,u):
        i=self.g.idx(u)
        pairs=[(Q(L[i],self.scale),Q(U[i],self.scale)) for L,U in self.layers]
        a,b=self.g.mass(u)
        assert 1+sum(p[0] for p in pairs)<=b and 1+sum(p[1] for p in pairs)>=a
        return pairs

    def bound(self,u,r=Q(1,2),d=0,a=12,cap=K):
        u,r,d=map(Q,(u,r,d))
        assert 0<r<=1 and d<r*r
        m,top=self.mass(u,a)
        A,B,C=self.shape(u)
        x,y=cap*B[1],cap*C[1]
        assert m>x+y and top>0
        # S(-r) = r^2 M - (r+r^2) P - r^2(1+r) C3 - r^2(1-r^2) C4.
        debit = r*r*((1+r)*x+(1-r*r)*y)
        floor=r*r-debit/m
        pos=((r*r-d)*m-debit)/(r+r*r)
        assert (floor-d)*m == pos*(r+r*r)
        independent=-r+r*r*A[1]-r**3*B[0]+r**4*C[1]
        den=sum(p[int(independent<=0)] for p in (A,B,C))+1
        out=dict(u=str(u),r=str(r),tolerance=str(d),start=str(a),cap=str(cap),
                 lower_sieve_formula=[below(m),above(top)],
                 ordinary=[[below(p),above(q)] for p,q in (A,B,C)],
                 C3_upper=above(x),C4_upper=above(y),C2_if_sparse_lower=below(m-x-y),
                 sparse_floor_lower=below(floor),G_lower=below(pos),
                 G_at_zero_lower=below(floor*m/(r+r*r)),
                 raw_sign_cost_upper=above(debit),
                 model=dict(independent_upper=above(independent/den),
                            MF_lower=below((r*r*A[0]+r**4*C[0])/(A[1]+C[1]))))
        return out

    def shell(self):
        g=self.g
        # All quantities as in X22's central version. Flip the tiny missed
        # interval onto the semiprime source before sieving the prime side.
        R=g.sieve(8)[0]
        miss_lo,miss_hi=x22.log_interval(Q(101,99))
        h=g.mass(8)[1]-1-miss_lo
        a=Q(g.low[0][g.idx(6)],g.unit)
        b=Q(g.high[1][g.idx(6)],g.unit)
        T=2*x22.log_interval(297)[1]
        alpha=Q(6,5)
        charge=alpha*h*(b/a)/(1+(alpha-1)*h/(b*T))
        gap=lambda debit: R-debit-charge
        return dict(UH_upper=above(h),E_lower=below(miss_lo),E_upper=above(miss_hi),
                    base_lower=below(R),band_lower=below(a),band_upper=above(b),
                    ratio_upper=above(b/a),k_upper=above(b*T),charge_upper=above(charge),
                    gap_old_strip=below(gap(16*x22.log_interval(Q(100,99))[1])),
                    gap_product_BV=below(gap(4*miss_hi)),gap_product_WZS=below(gap(K*miss_hi)))

    def scan(self):
        # Grid-selection diagnostics. Proofs only use preassigned rational u.
        def valuation(n):
            u=Q(n,1000)
            B,C=(p[1] for p in self.shape(u)[1:])
            m=self.mass(u)[0]
            return u,m,B,C
        rows=[valuation(i) for i in range(4000,5001)]
        values=[]
        for r in (Q(1,2),Q(2,3),Q(3,4),Q(4,5),Q(1)):
            x,u=max((r*r*(1-K*((1+r)*B+(1-r*r)*C)/m),u) for u,m,B,C in rows)
            values.append(dict(r=str(r),u=str(u),floor_lower=below(x)))
        min_ratio,u=min(((B+C)/m,u) for u,m,B,C in rows)
        return dict(u_step='1/1000',maxima_of_bounds=values,
                    min_ratio_u=str(u),min_ratio_upper=above(min_ratio))

    def run(self):
        rows=[self.bound(*p) for p in [
          (4,Q(1,2),Q(1,50)),(Q(22,5),Q(1,2),Q(3,80)),(5,Q(1,2),Q(1,100)),
          (Q(43,10),Q(3,4),0),(Q(22,5),Q(1,2),0,7),
          (Q(22,5),Q(2,5),0,12,4),(5,Q(1,10),0,5),(4,1,0)]]
        return dict(grid=self.h,scale=self.scale,digits=9,units='S(N) |I|/log^2(N)',
                    rows=rows,grid_scan=self.scan(),shell=self.shell())


if __name__=='__main__':
    print(json.dumps(Audit().run(),indent=2,ensure_ascii=False))
