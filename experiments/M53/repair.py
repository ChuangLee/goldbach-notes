"""Floating replay of the repair on (1/6,1/4]. enclose.py certifies the inequalities."""
from array import array
from functools import lru_cache
from math import exp, log
from enclose import coeff

a,b = 1/6,1/4
M3,M4 = 1+exp(-2),1-exp(-2)
ell=log(5/3)
ramp=log(15/11)


def integrate(f,l,r,n=64):
    if r<=l:return 0.
    # Interior Gauss nodes avoid endpoint convention in the bands.
    step=(r-l)/n
    return step/2*sum(f(l+step*(j+d)) for j in range(n) for d in (.2113248654051871,.7886751345948129))


def logmass(D,l,r):
    return log((D-l)*r/((D-r)*l)) if l<r else 0.


def rate(k):
    return exp(-2)*float(coeff(k))


def lam(v):
    return 0. if v<=12 else 1. if v>=16 else log((v-1)/11)/ramp


def L1(t,y):
    return logmass(1-t-y,y,a)


def L2(t,y):
    return log(4*(1-t-y)-1) if y<=1/8 else 0.


def pool(D,r):
    return log(4*(D-r)-1)


def W(y):
    D=1-y
    return integrate(lambda r:pool(D,r)/(r*(D-r)),y,a)


class Replay:
    def __init__(self,end=40,n=512):
        self.end,self.n=end,n
        top=n*end
        row=array('d',[0.])*n+array('d',[1.])*(top+1-n)
        self.A=[None,row]
        for k in range(2,end+1):
            prev=row
            row=array('d',[0.])*(top+1)
            acc=0.
            for i in range((k-1)*n,top-n):
                acc+=(prev[i]/i+prev[i+1]/(i+1))*.5
                row[i+n+1]=acc
            self.A.append(row)
        self.d=[0.,0.]+[rate(i) for i in range(2,end+4)]

    def ref(self,k,v):
        if v<k:return 0.
        if v>self.end:raise ValueError("Increase Replay(end=...) to include this quotient cutoff.")
        i=int(v*self.n)
        row=self.A[k]
        if i==self.n*self.end:return row[i]
        return row[i]+(row[i+1]-row[i])*(v*self.n-i)

    def shift(self,r,v):
        return sum(self.d[k+r]*self.ref(k,v) for k in range(1,int(v)+1))

    def total(self,v):
        return sum(self.ref(k,v) for k in range(1,int(v)+1))

    def delta(self,t):
        if t>b:return 0.
        v=1/t-1
        chi=min(1.,log(v/3)/ell)
        return ((1-self.shift(0,v+1))/ell if t>a else 0.)-chi*self.shift(1,v)

    def H(self,t,v):
        return self.delta(t)+self.shift(1,v)

    def R(self,t,v):
        d=1-t
        if v<=6*d:return 0.
        return (M3*log((v-1)/(6*d-1))
                +M4*integrate(lambda w:L1(t,d/w)/(w-1),6*d,v)
                +M4*integrate(lambda w:L2(t,d/w)/(w-1),8*d,v))

    @lru_cache(maxsize=8192)
    def crossing(self,t):
        l,h=6*(1-t),12.
        for _ in range(28):
            v=(l+h)/2
            if self.R(t,v)<self.H(t,v):l=v
            else:h=v
        return h

    def single(self,t,v):
        """Excess above ordinary at a marked coordinate; v>=1."""
        return max(0.,self.H(t,v)-self.R(t,v)) if v<12 else 0.

    def pair(self,v):
        return (1-lam(v))*self.shift(2,v)

    def pair_change(self,y,t,r):
        v=(1-t-r)/y
        if v<=12:return 0.
        return -(self.shift(2,v)/ramp if v<16 else 0.)-lam(v)*self.shift(3,v-1)

    def pair_to_single(self,y,t):
        if y>1/18:return 0.
        d=1-y-t
        cuts=sorted({a,b,*[z for z in (1-t-12*y,1-t-16*y) if a<z<b]})
        return sum(integrate(lambda r:self.pair_change(y,t,r)*d/(r*(d-r)),l,h,12)
                   for l,h in zip(cuts,cuts[1:]))

    def change3(self,y,t):
        v=(1-t)/y
        if v<self.crossing(t):return -M3
        return -self.shift(2,v-1)-self.pair_to_single(y,t)

    def drop4(self,y,t):
        return (1-t)/y<self.crossing(t)

    @lru_cache(maxsize=64)
    def pay(self,k,y):
        """Constant density increment on the unmarked compensating cells."""
        D=1-y
        if k==3:
            return -integrate(lambda t:self.change3(y,t)*D/(t*(D-t)),a,b,120)/pool(D,0)
        def f(t):
            low=-M4*(L1(t,y)+L2(t,y)) if self.drop4(y,t) else 0.
            return (low+.5*self.pair_to_single(y,t))/(t*(D-t))
        return -integrate(f,a,b,120)/W(y)

    def density(self,row):
        """Density with respect to nu_k on one sorted simplex. Use interior points."""
        row=sorted(row)
        k=len(row)
        assert row[0]>0 and abs(sum(row)-1)<1.e-9
        if k==1:return 0.
        if k==2:return 1+self.d[2]+self.delta(row[0])
        y=row[0]
        if k>4 or y>=a:return 1+rate(k)
        if k==3:
            t=row[1]
            if a<t<=b:return M3+self.change3(y,t)
            return M3+(self.pay(3,y) if t>b else 0.)
        r,t,z=row[1:]
        if a<r<=b and a<t<=b:return M4+self.pair_change(y,r,t)
        if r<a and a<t<=b:return 0. if self.drop4(y,t) else M4
        if a<r<=b and t>b and y<=1/8:return 0. if self.drop4(y,r) else M4
        if r<a and t>b:return M4+self.pay(4,y)
        return M4

    def information(self,n=400):
        """Moments of H = number of marked non-minimum coordinates at u=12."""
        def layer(v,r,start):
            return sum((1+self.d[k+r])*self.ref(k,v) for k in range(start,int(v)+1))
        def L(u):
            return integrate(lambda t:layer((1-t)*u,1,2)/(t*(1-t)),a,b,n)
        def dbl(h):
            w=2*log(min(b,h-a)/max(a,h-b))/h
            return w*layer((1-h)*12,2,1)/(1-h)
        pair=integrate(dbl,2*a,a+b,n)+integrate(dbl,a+b,2*b,n)
        upper=integrate(lambda t:2*(1+self.ref(3,12*(.5-t)))/(t*(.5-t)),a,b,n)
        mass=layer(12,0,3)
        cell=layer(6,0,3)-layer(4,0,3)
        semi=M3*ell+1-self.shift(0,6)
        loss=semi+L(12)-upper
        d1=(L(12)-cell)/mass
        d2=(L(12)+pair-2*L(6)+cell)/mass
        weights=[1-1.5*d1+.5*d2,2*d1-d2,.5*(d2-d1)]
        dual=.04-.14*(d1-loss/mass)+sum(.5*w*log(2-exp(2*(.04-.14*i))) for i,w in enumerate(weights))
        return dict(mass=mass,semi=semi,cell=cell,one=L(12),one6=L(6),pair=pair,
                    upper=upper,loss=loss,H1=d1,H2=d2,quadratic_weights=weights,
                    JS_floor_nats=dual)


def output():
    q=Replay()
    return dict(information=q.information(),band=[a,b],parameter=2,
                crossing=[dict(t=t,v=q.crossing(t),excess_18_old=q.H(t,18),
                               excess_18_new=q.single(t,18)) for t in (a+1.e-8,.18,.2,.22,.24,b)],
                double=[dict(v=v,before=q.shift(2,v),after=q.pair(v)) for v in (8,12,14,16,18,24,32)],
                unmarked_payment=[dict(y=y,g3=M3+q.pay(3,y),g4=M4+q.pay(4,y))
                                  for y in (.03,.04,.05,.06,.08,.1,.12,.14,.16)])
