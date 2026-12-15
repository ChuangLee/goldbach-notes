"""All hidden histograms of block counts from two levels of locks.

No partitions or matrices indexed by partitions are enumerated here.
The output annihilator is primitive over Z in increasing powers.
See experiments/X51/contents.md for the common cell theorem.
"""
from math import gcd
from collections import Counter

import mixtures
from quotient import number
from tilings import area


def boundary(m,r,s):
    """Intersection of all diagrams of area m in height r and width s."""
    if r*s<m:
        return []
    return [min(s,1+(m-1-u*s)//(r-u))
            for u in range(min(r,1+(m-1)//s))]


def polynomial(shape,z):
    roots=Counter(j+i*z for i,size in enumerate(shape) for j in range(size))
    coeff=[1]
    for x,n in sorted(roots.items()):
        a,b=x.numerator,x.denominator
        for _ in range(n):
            coeff=[b*i-a*j for i,j in zip([0]+coeff,coeff+[0])]
    if gcd(*coeff)!=1:
        raise ArithmeticError('non-primitive product')
    return coeff,[[str(x),n] for x,n in sorted(roots.items())]


def solve(data):
    args={'m','h','j','z'}
    if not isinstance(data,dict) or not args<=data.keys() or set(data)-args-{'globals'}:
        raise ValueError('provide m, h, j, z and optional global tables')
    m,h,j,z=(data[k] for k in ('m','h','j','z'))
    old=area(m,h,j,z)
    z=number(z)
    r,s=old['rows'],old['columns']
    tests=data.get('globals',{})
    if (not isinstance(tests,dict) or not all(isinstance(k,str) and k
            and isinstance(f,list) and len(f)==m for k,f in tests.items())):
        raise ValueError('each global report needs m entries for 1,...,m blocks')
    tests={k:list(map(number,f)) for k,f in tests.items()}
    if r*s<m:
        return dict(m=m,old=old,dimension=0,common=None,roots=[],generator=None,
                    possible=True,using={})
    shape=boundary(m,r,s)
    g,roots=polynomial(shape,z)
    n=m+2-len(g)
    result=dict(m=m,old=old,dimension=n,common=shape,roots=roots,generator=g)
    if not g[1]:
        return dict(**result,possible=True,using={})
    if not tests:
        return dict(**result,possible=False,contrast={str(i):x for i,x in enumerate(g) if x})
    # Check on a basis t^shift G. A solution here is valid modulo all old reads.
    rows={}
    prime={}
    for i in range(n):
        rows[str(i)]={k:str(sum(x*y for x,y in zip(g[1:],f[i:i+len(g)-1])))
                      for k,f in tests.items()}
        prime[str(i)]=g[1] if i==0 else 0
    out=mixtures.solve(dict(rows=rows,known=sorted(tests)),prime)
    if out['possible']:
        return dict(**result,possible=True,using=out['formula'])
    diff=Counter()
    for sign,bag in zip((1,-1),out['cuts'][-1]['worlds']):
        for i,c in bag.items():
            for k,x in enumerate(g):
                diff[int(i)+k]+=sign*c*x
    assert diff[1] and not diff[0] and max(diff)<=m
    assert all(not sum(x*diff[i] for i,x in enumerate(f,1)) for f in tests.values())
    div=gcd(*diff.values())
    return dict(**result,possible=False,contrast={str(i):v//div for i,v in sorted(diff.items()) if v})
