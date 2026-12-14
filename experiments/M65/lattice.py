"""Exact short-vector proof for the least mass that can hide an empty cell."""
from fractions import Fraction as Q
from pathlib import Path
from math import comb, isqrt
import json
import sys

HERE=Path(__file__).resolve().parent


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def combine(c,rows):
    return [dot(c,col) for col in zip(*rows)]


def determinant(rows):
    a=[list(map(Q,r)) for r in rows]
    d=1
    for i,r in enumerate(a):
        j=next(j for j in range(i,len(a)) if a[j][i])
        if i!=j:
            a[j],a[i]=a[i],a[j]
            d=-d
        d*=a[i][i]
        for h in range(i+1,len(a)):
            v=a[h][i]/a[i][i]
            a[h]=[x-v*y for x,y in zip(a[h],a[i])]
    return d


def differences(k):
    return [[(-1)**(h-i)*comb(k+1,h-i) if h>=i else 0 for h in range(15)]
            for i in range(14-k)]


def shortest(k,transform):
    size=14-k
    assert len(transform)==size and all(len(row)==size and all(type(t)==int for t in row)
                                        for row in transform)
    assert abs(determinant(transform))==1
    basis=[combine(r,differences(k)) for r in transform]
    orth,mu,norm=[],[],[]
    for row in basis:
        u=[dot(row,o)/v for o,v in zip(orth,norm)]
        ortho=[Q(x)-sum(c*o[j] for c,o in zip(u,orth)) for j,x in enumerate(row)]
        orth.append(ortho)
        mu.append(u)
        norm.append(dot(ortho,ortho))

    def candidate(v):
        if v[0]<0:
            v=[-x for x in v]
        return sum(map(abs,v))//2,v

    best=min(candidate(v) for v in basis if v[0])
    coeff=[0]*size
    nodes=0
    def visit(i,residual):
        nonlocal best,nodes
        nodes+=1
        if i<0:
            v=combine(coeff,basis)
            if v[0]>0:
                best=min(best,candidate(v))
            return
        offset=sum((coeff[j]*mu[j][i] for j in range(i+1,size)),Q())
        d=offset.denominator
        radius=isqrt((residual*d*d)//norm[i])
        lo=-((radius+offset.numerator)//d)
        hi=(radius-offset.numerator)//d
        for w in range(lo,hi+1):
            coeff[i]=w
            visit(i-1,residual-(w+offset)**2*norm[i])

    # Equal first k power sums already force equality at mass <= k (Newton).
    # At smaller-than-seed mass m, each sign contributes at most m^2.
    seed=best[0]
    if seed>k+1:
        visit(size-1,Q(2*(seed-1)**2))
    m,v=best
    assert v[0]>0 and sum(t for t in v if t>0)==m>=k+1
    assert all(dot(v,[comb(h,j) for h in range(15)])==0 for j in range(k+1))
    return dict(order=k,seed=seed,minimum=m,witness=v,nodes=nodes)


def lift(k):
    # The same two optimal trades preserve both endpoint distributions.
    assert k in (12,13)
    def term(i,j):
        if min(i,j)<0:
            return 0
        return (-1)**(i+j)*comb(6,i)*comb(6,j)
    if k==12:
        return [[term(i,j)-term(i-1,j-1) for j in range(8)] for i in range(8)]
    return [[(-1)**(i+j)*comb(7,i)*comb(7,j) for j in range(8)] for i in range(8)]


def certify():
    bases=json.loads((HERE/'bases.json').read_text())
    out={}
    for k in range(1,14):
        r=shortest(k,bases[str(k)])
        print(k,r['seed'],r['minimum'],r['nodes'],flush=True)
        if k in (12,13):
            mat=lift(k)
            assert mat[0][0]==1 and not any(map(sum,mat)) and not any(map(sum,zip(*mat)))
            assert sum(abs(t) for row in mat for t in row)==2*r['minimum']
            for u in range(8):
                for v in range(8):
                    if u+v<=k:
                        assert sum(mat[i][j]*comb(i,u)*comb(j,v)
                                   for i in range(8) for j in range(8))==0
            r['lift']=mat
        out[k]=r
    return out


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('run with assertions')
    if '--basis' in sys.argv:
        from sympy import Matrix
        d={k:[list(map(int,r)) for r in Matrix(differences(k)).lll_transform(delta=.9)[1].tolist()]
           for k in range(1,14)}
        (HERE/'bases.json').write_text(json.dumps(d,separators=(',',':'))+'\n')
    raw=json.dumps(certify(),separators=(',',':'))+'\n'
    dest=HERE/'thresholds.json'
    if '--write' in sys.argv:
        dest.write_text(raw)
    else:
        assert dest.read_text()==raw
