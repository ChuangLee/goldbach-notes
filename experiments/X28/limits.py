"""Outward integer rectangles for the linear sieve delay equations.

L(s) = exp(-gamma) s f(s), U(s) = exp(-gamma) s F(s).
All reported endpoints are rational. No floating-point sieve data.
"""
from fractions import Fraction as Q
import json


def ceildiv(n,d):
    return -(-n//d)


def decimal(x,up,den=10**6):
    k=x*den
    return Q(ceildiv(k.numerator,k.denominator) if up else k.numerator//k.denominator,den)


class Grid:
    unit=10**15

    def __init__(self,h=48000,limit=15):
        if h<=0 or h%120 or limit<15:
            raise ValueError('grid must fit the declared endpoints')
        self.h=h
        # Starting pair on [1,2], continuing U=2 through 3 follows from L=0.
        L=[0]*(2*h+1)
        l=L.copy()
        U=[2*self.unit]*(2*h+1)
        u=U.copy()
        for i in range(2*h,limit*h):
            j=i-h
            # For j/h <= t <= (j+1)/h, both numerators are nondecreasing.
            L.append(L[-1]+U[j]//(j+1))
            l.append(l[-1]+ceildiv(u[j+1],j))
            U.append(U[-1]+L[j]//(j+1))
            u.append(u[-1]+ceildiv(l[j+1],j))
        self.low=(L,U)
        self.high=(l,u)

    def idx(self,s):
        j=Q(s)*self.h
        if j.denominator!=1 or j<self.h or j>=len(self.low[0]):
            raise ValueError('off grid')
        return int(j)

    def mass(self,k):
        j=self.idx(k)
        return tuple(Q(a[j]+b[j],2*self.unit) for a,b in (self.low,self.high))

    def sieve(self,k):
        j=self.idx(Q(k)/2)
        return Q(2*self.low[0][j],self.unit), Q(2*self.high[1][j],self.unit)

    def row(self,k):
        a,b=self.sieve(k)
        r,t=self.mass(k)
        return [decimal(a,False),decimal(b,True),decimal(r-1,False),decimal(t-1,True)]

    def integral(self,k,b,at,which):
        """Integral k g(at-u) / ((at-u) u) from 1 to k/b."""
        first=self.h
        last=self.idx(Q(k)/b)
        x=self.idx(at)
        if x-last<first:
            raise ValueError('sieve parameter below one')
        # k*h is integral on this grid.
        mult=self.idx(k)
        bot=top=0
        lo,hi=self.low[which],self.high[which]
        for j in range(first,last):
            v=x-j
            bot+=mult*lo[v-1]//(v*(j+1))
            top+=ceildiv(mult*hi[v],(v-1)*j)
        return Q(bot,self.unit),Q(top,self.unit)

    def singleton(self,k,b):
        a,d=self.sieve(k)
        a-=self.integral(k,b,Q(k)/2,1)[1]
        d-=self.integral(k,b,Q(k)/2,0)[0]
        if a<=0:
            raise ValueError('need a positive lower coefficient')
        massK=sum(self.integral(k,b,k,t)[0] for t in (0,1))/2
        e0,e1=self.mass(b)
        c0=massK-self.mass(k)[1]+e0
        gap=a*(1+c0)-d*(e1-1)
        return {key:str(decimal(x,up)) for key,x,up in (
            ('a',a,False),('b',d,True),('C_lower',c0,False),
            ('E_upper',e1-1,True),('gap_lower',gap,False))}


def report():
    g=Grid()
    rows={k:g.row(k) for k in range(5,13)}
    rows["24/5"]=g.row(Q(24,5))
    stats={}
    for i,j in [(7,9),(8,8),(8,9),(9,9),(10,10),(12,12)]:
        a,b,r,t=rows[i]
        l,u,s,v=rows[j]
        cap=u*t-a
        stats[f'{i}/{j}']=dict(base_lo=str(decimal(r*s,False)),
                                cap_hi=str(decimal(cap,True)),
                                need_hi=str(decimal(cap/(r*s),True)),
                                floor_lo=str(decimal(l*r-b,False)),
                                margin95_lo=str(decimal(r*s*Q(19,20)-cap,False)))
    return dict(grid=g.h,scale=g.unit,fields=['lower','upper','mass_lo','mass_hi'],
                rows={str(k):list(map(str,v)) for k,v in rows.items()},cross=stats,
                singleton={'12/5':g.singleton(12,5),'14.5/6':g.singleton(Q(29,2),6)})


if __name__=='__main__':
    print(json.dumps(report(),indent=2))
