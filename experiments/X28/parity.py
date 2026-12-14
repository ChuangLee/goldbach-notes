"""X22 parity model on all X28 thresholds. Exact outward intervals, no integer pairing."""
from fractions import Fraction as Q
import json
from limits import Grid, decimal


class I:
    def __init__(self,a,b=None):
        self.lo,self.hi=Q(a),Q(a if b is None else b)
        assert self.lo<=self.hi

    def __add__(self,x):
        return I(self.lo+x.lo,self.hi+x.hi)

    def __sub__(self,x):
        return I(self.lo-x.hi,self.hi-x.lo)

    def __mul__(self,x):
        v=[a*b for a in (self.lo,self.hi) for b in (x.lo,x.hi)]
        return I(min(v),max(v))

    def __truediv__(self,x):
        assert x.lo>0
        return self*I(1/x.hi,1/x.lo)


one=I(1)


def report():
    grid=Grid()
    rows={}
    for s in ('24/5','6','8','9'):
        k=Q(s)
        idx=grid.idx(k)
        a,b=grid.low
        c,d=grid.high
        v=I(Q(b[idx]-c[idx],2*grid.unit),Q(d[idx]-a[idx],2*grid.unit))
        z=I(*grid.mass(k))
        # Every nonnegative source, every t in [0,1] passes these linear screens.
        lo,hi=grid.sieve(k)
        assert lo<z.lo-max(abs(v.lo),abs(v.hi))<=z.hi+max(abs(v.lo),abs(v.hi))<hi
        rows[s]=(z-one,one-v)
    result={}
    for t in (Q(0),Q(4,5),Q(1)):
        level={}
        for i,j,theta,key in (('6','8',Q(13,20),'cover'),('24/5','8',Q(3,5),'four'),
                              ('8','9',Q(19,20),'cross')):
            x,h=rows[i]
            y,g=rows[j]
            T=x*y-I(t)*h*g
            V=x*y if key=='cross' else (x+one)*y+I(t)*(one-h)*g
            ratio=T/V
            # Integer millionths are exact fields for the comparison graph.
            lo=int(decimal(ratio.lo,False)*10**6)
            hi=int(decimal(ratio.hi,True)*10**6)
            assert hi<theta*10**6 if t else lo>theta*10**6
            level[key]=dict(lower_ppm=lo,upper_ppm=hi)
        result[str(t)]=dict(PP=str(1-t),readings=level)
    return result


if __name__=='__main__':
    print(json.dumps(report(),indent=2))
