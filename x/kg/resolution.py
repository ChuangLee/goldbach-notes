"""Exact recovery and explicit indistinguishable tables from aggregate moments.

Independent nonnegative rational capacities at distinct nonnegative sites.
The target is mass at zero. No joint feasibility beyond the box is assumed.
"""
from math import prod
from fractions import Fraction
import quotient


def read(data):
    if (not isinstance(data,dict) or set(data)-{'order','sites','caps'}
            or not {'order','caps'}<=data.keys()):
        raise ValueError('expected order, caps, optional sites')
    caps=data['caps']
    k=data['order']
    if type(k)!=int or k<0 or not isinstance(caps,list) or not caps:
        raise ValueError('nonnegative order and a list of capacities required')
    x=data.get('sites',list(range(len(caps))))
    if (not isinstance(x,list) or not all(type(v)==int for v in x)
            or len(x)!=len(caps) or x[0]!=0 or x!=sorted(set(x))):
        raise ValueError('increasing integer sites starting at zero required')
    h=[quotient.number(v) for v in caps]
    if any(v<0 for v in h):
        raise ValueError('negative capacity')
    return x,h,k


def coefficients(roots):
    c=[Fraction(1)]
    for r in roots:
        c=[a-b/r for a,b in zip(c+[0],[Fraction()]+c)]
    return c


def optimum(x,h,k):
    # Replace one root at a time. Its reciprocal is a one-dimensional
    # weighted L1 location parameter. Strict improvement prevents cycling.
    roots=[j for j,v in enumerate(h) if j and v][:k]
    changes=0
    while True:
        z=[prod(x[r]-t for r in roots) for t in x]
        d=[-w*((u>0)-(u<0)) for w,u in zip(h,z)]
        for i,r in enumerate(roots):
            other=[u//(x[r]-t) if j!=r else prod(x[s]-t for s in roots if s!=r)
                   for j,(u,t) in enumerate(zip(z,x))]
            w=[t*c*abs(zj) for t,c,zj in zip(x,h,other)]
            total=sum(w)
            left=sum(w[:r])
            if 2*left<=total<=2*(left+w[r]):
                # This direction vanishes at all the other roots and at zero.
                d[r]=-sum(u*t*v for u,t,v in zip(d,x,other) if t!=x[r])/(x[r]*other[r])
                continue
            cum=0
            for j,v in enumerate(w):
                cum+=v
                if 2*cum>=total:
                    roots[i]=j
                    changes+=1
                    break
            break
        else:
            break
    loss=sum((c*abs(u) for c,u in zip(h[1:],z[1:])),Fraction())/z[0]
    d[0]=loss
    radius=min(loss,h[0])/2
    if loss>h[0]:
        d=[a*h[0]/loss for a in d]
        poly=[Fraction(0)]
    else:
        poly=coefficients(sorted(x[r] for r in roots))
    return [max(t,0) for t in d],[max(-t,0) for t in d],poly,loss,changes,sorted(x[r] for r in roots),radius


def check(data,c):
    """Check matching lower and upper bounds without trusting the solver."""
    x,h,k=read(data)
    a,b=([quotient.number(v) for v in row] for row in c['rivals'])
    q=[quotient.number(v) for v in c['polynomial']]
    gap=quotient.number(c['diameter'])
    if (not q or len(q)>k+1 or len(a)!=len(h) or len(b)!=len(h)
            or any(not 0<=u<=w or not 0<=v<=w for u,v,w in zip(a,b,h))):
        raise ValueError('candidate leaves box or degree range')
    for r in range(min(k+1,len(x))):
        if sum((u-v)*t**r for u,v,t in zip(a,b,x)):
            raise ValueError('given moments differ')
    # Beyond the number of sites, Vandermonde already implies identical rows.
    residual=[(t==0)-sum(u*t**r for r,u in enumerate(q)) for t in x]
    bound=sum(c*abs(v) for c,v in zip(h,residual))
    if (bound!=gap or a[0]-b[0]!=gap or 2*quotient.number(c['radius'])!=gap
            or 2*quotient.number(c['constant'])!=sum(c*v for c,v in zip(h,residual))):
        raise ValueError('loss, target or midpoint incorrect')
    return True


def solve(data):
    x,h,k=read(data)
    a,b,q,loss,pivots,roots,radius=optimum(x,h,k)
    center=(h[0]-sum(c*sum(u*t**r for r,u in enumerate(q)) for c,t in zip(h,x)))/2
    out=dict(order=k,roots=roots,pivots=pivots,normalized_tail=str(loss),
             diameter=str(2*radius),radius=str(radius),constant=str(center),
             polynomial=list(map(str,q)),rivals=[list(map(str,a)),list(map(str,b))])
    check(data,out)
    return out
