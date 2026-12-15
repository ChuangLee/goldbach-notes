"""Decide a shape statistic from weighted counts of partial partitions.

Use the action of the full label permutation group. One unknown per integer
partition suffices for an invariant target. Positive answers give a formula
in the sums over ALL locks of each shape. Negative answers give primitive
integer weights PER labelled partition, checked with a second enumeration.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb, factorial, gcd, lcm, prod

from quotient import number, Span


@lru_cache(256)
def parts(n, bound):
    if not n:
        return ((),)
    return tuple((a,)+rest for a in range(min(n,bound),0,-1)
                 for rest in parts(n-a,a))


def multiplicity(shape):
    return factorial(sum(shape))//prod(factorial(a)**c*factorial(c)
                                       for a,c in Counter(shape).items())


def key(shape):
    return ','.join(map(str,shape))


@lru_cache(4096)
def contained(shape):
    ways=[[(a,)*i+(comb(c,i),) for i in range(c+1)]
          for a,c in Counter(shape).items()]
    return tuple((sum((v[:-1] for v in t),()),prod(v[-1] for v in t))
                 for t in product(*ways))


def measures(data):
    if (not isinstance(data,dict) or not {'m','reads'}<=data.keys()
            or set(data)-{'m','reads','target'} or type(data['m'])!=int
            or data['m']<=0 or not isinstance(data['reads'],list)):
        raise ValueError('expected m and a list of reads')
    m=data['m']
    reads=[]
    for f in data['reads']:
        if not isinstance(f,dict) or 'through' not in f or set(f)-{'through','z','moment','above'}:
            raise ValueError('expected through and optional z, moment and above')
        z=number(f.get('z',1))
        h=f['through']
        t=f.get('above',0)
        j=f.get('moment',0)
        if (not z or any(type(x)!=int or x<0 for x in (h,t,j)) or h>m or t>m):
            raise ValueError('requires nonzero z, nonnegative integers, cutoffs at most m')
        reads.append((h,z,j,t))
    return m,reads


def weight(w,f):
    _,z,j,t=f
    return z**len(w)*len(w)**j if w[0]>t else 0


def target(data,shapes):
    m=data['m']
    vals=data.get('target',{str(m):1})
    if not isinstance(vals,dict) or not vals.keys()<={key(w) for w in shapes}:
        raise ValueError('unexpected shape, use comma-separated decreasing parts')
    return {w:v for w in shapes if (v:=number(vals.get(key(w),0)))}


def columns(shapes,reads):
    result={}
    for w in shapes:
        for i,f in enumerate(reads):
            val=weight(w,f)
            if val:
                for u,c in contained(w):
                    if sum(u)<=f[0]:
                        result.setdefault((i,u),{})[w]=val*c
    return result


def check_rival(m,reads,delta):
    """For each individual locked partition, enumerate every completion."""
    size={w:multiplicity(w) for u in range(m+1) for w in parts(u,u)}
    for i,f in enumerate(reads):
        for t in range(f[0]+1):
            for fixed in parts(t,t):
                total=0
                for rem in parts(m-t,m-t):
                    w=tuple(sorted(fixed+rem,reverse=True))
                    if w in delta:
                        total+=size[rem]*delta[w]*weight(w,f)
                if total:
                    raise ArithmeticError((i,fixed,total))


def solve(data):
    m,reads=measures(data)
    shapes=parts(m,m)
    goal=target(data,shapes)
    seen=Span()
    base=columns(shapes,reads)
    for i,u in sorted(base,key=lambda w:(sum(w[1]),w)):
        seen.insert((i,u),base[i,u])
    residual,rep=seen.reduce(goal)
    summary=dict(m=m,shapes=len(shapes),rank=len(seen.pivots),reports=len(base))
    if not residual:
        expr=[[i,list(u),str(a)] for (i,u),a in rep.items()]
        for w in shapes:
            if sum(a*base[k].get(w,0) for k,a in rep.items())!=goal.get(w,0):
                raise ArithmeticError('invalid formula')
        return dict(**summary,possible=True,formula=expr)
    free=min(residual)
    vec={free:1/residual[free]}
    for w,(line,_) in reversed(list(seen.pivots.items())):
        vec[w]=-sum(a*vec.get(k,0) for k,a in line.items() if k!=w)
    lifted={w:v/multiplicity(w) for w,v in vec.items() if v}
    scale=lcm(*(a.denominator for a in lifted.values()))
    div=gcd(*(int(scale*a) for a in lifted.values()))
    delta={w:int(scale*v)//div for w,v in lifted.items()}
    check_rival(m,reads,delta)
    score=sum(delta[w]*multiplicity(w)*goal.get(w,0) for w in delta)
    if score<=0:
        raise ArithmeticError('indistinguishable pair lost the target gap')
    return dict(**summary,possible=False,gap=str(score),modulus=max(map(abs,delta.values())),
                per_partition={key(w):v for w,v in sorted(delta.items())})


def area(m,h,j,z):
    """Independent Jack prediction. No elimination or fitted parameters."""
    z=number(z)
    if (z>=0 or any(type(x)!=int for x in (m,h,j))
            or not (0<=h<m and 0<=j<m)):
        raise ValueError('negative rational z and cutoffs in [0,m)')
    a,b=-z.numerator,z.denominator
    r,s=m-h-1,m-j-1
    size=r*s-max(0,r-b)*max(0,s-a)
    return dict(rows=r,columns=s,avoid=[b+1,a+1],area=size,possible=m>size)
