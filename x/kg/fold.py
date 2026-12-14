"""Convert a bivariate minorant with a rank-one interaction to one product sum."""
from fractions import Fraction as Q
from math import comb,gcd,lcm,ceil
from functools import reduce
from moments import accepts,CAP

S=range(CAP+1)


def primitive(v):
    den=reduce(lcm,(t.denominator for t in v),1)
    a=[int(t*den) for t in v]
    d=reduce(gcd,a)
    if next(t for t in a if t)<0:
        d=-d
    return [t//d for t in a],Q(d,den)


def factor(weights):
    if not accepts('dualweights',weights):
        raise ValueError('need rational weights')
    terms=[(u,v,Q(w)) for u,v,w in weights]
    h=[[sum((w*comb(i,u)*comb(j,v) for u,v,w in terms),Q()) for j in S] for i in S]
    c=h[0][0]
    x=[h[i][0]-c for i in S]
    y=[h[0][j]-c for j in S]
    cross=[[h[i][j]-c-x[i]-y[j] for j in S] for i in S]
    pivot=next(((i,j) for i in S for j in S if cross[i][j]),None)
    if not pivot:
        raise ValueError('no interaction')
    r,s=pivot
    a,alpha=primitive([cross[i][s] for i in S])
    b,beta=primitive(cross[r])
    t=alpha*beta/cross[r][s]
    for i in S:
        for j in S:
            if h[i][j]>int(i==j==0):
                raise ValueError('input inequality fails')
            if cross[i][j]!=t*a[i]*b[j]:
                raise ValueError('interaction has rank above one')
    return dict(a=a,b=b,scale=str(t),left=list(map(str,x)),right=list(map(str,y)),bias=str(c))


def project(grid,weights):
    if not accepts('hitmatrix',grid):
        raise ValueError('expected counts')
    kernel=factor(weights)
    score=sum(kernel['a'][i]*kernel['b'][j]*grid[i][j] for i in S for j in S)
    return dict(kernel=kernel,left=list(map(sum,grid)),right=list(map(sum,zip(*grid))),score=score)


def tighten(r):
    """Raise one marginal coefficient at a time until a cell binds."""
    k=r['kernel']
    a,b,t,c=k['a'],k['b'],Q(k['scale']),Q(k['bias'])
    x,y=list(map(Q,k['left'])),list(map(Q,k['right']))
    def slack(i,j):
        return int(i==j==0)-c-x[i]-y[j]-t*a[i]*b[j]
    def value():
        return c*sum(r['left'])+t*r['score']+sum(x[i]*r['left'][i]+y[i]*r['right'][i] for i in S)
    if any(slack(i,j)<0 for i in S for j in S):
        raise ValueError('false initial bound')
    before=value()
    for i in S:
        x[i]+=min(slack(i,j) for j in S)
    for j in S:
        y[j]+=min(slack(i,j) for i in S)
    if any(slack(i,j)<0 for i in S for j in S):
        raise ValueError('invalid tightening')
    v=value()
    return dict(value=str(v),before=str(before),integer_lower=max(0,ceil(v)),
                left=list(map(str,x)),right=list(map(str,y)))
