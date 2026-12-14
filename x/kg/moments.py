"""Finite hit counts. Certificates only see the declared observations."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import comb, prod
import price

CAP = 7
OPS = {
    'hitgrid': ('start','hitgrid',('hitmatrix',)),
    'middle': ('start','hitgrid',('middleN','hitsieve','hitworld')),
    'report': ('hitgrid','binom',('family','degree')),
    'truncate': ('binom','binom',('degree',)),
    'retain': ('binom','binom',('crosskeys',)),
    'minor2': ('binom','reading',('dualweights',)),
    'fold': ('hitgrid','product',('dualweights',)),
    'tighten': ('product','reading',()),
    'zero': ('binom','reading',('sense',)),
    'minor': ('binom','reading',('roots',)),
    'challenge': ('binom','reading',('hitmatrix',)),
}
KINDS = frozenset(kind for _,_,args in OPS.values() for kind in args)


def accepts(kind,x):
    if kind=='crosskeys':
        return (type(x) is list and len(x)<=CAP**2 and all(
            type(p) is list and len(p)==2 and all(type(t) is int and 1<=t<=CAP for t in p)
            for p in x) and len({tuple(p) for p in x})==len(x))
    if kind=='dualweights':
        if not (type(x) is list and 0<len(x)<=(CAP+1)**2):
            return False
        try:
            return all(type(p) is list and len(p)==3 and
                       all(type(t) is int and 0<=t<=CAP for t in p[:2]) and
                       price.number(p[2])!=0 for p in x) and len({tuple(p[:2]) for p in x})==len(x)
        except (ValueError,TypeError):
            return False
    if kind == 'hitmatrix':
        return (type(x) is list and len(x)==CAP+1 and
                all(type(row) is list and len(row)==CAP+1 and
                    all(type(t) is int and t>=0 for t in row) for row in x))
    if kind == 'middleN':
        return type(x) is int and 2**17<=x<=2**27 and x%2==0
    if kind == 'hitsieve':
        return type(x) is int and 7<=x<=255
    if kind == 'hitworld':
        return x in ('actual','shift210')
    if kind == 'family':
        return x in ('total','mixed')
    if kind == 'degree':
        return type(x) is int and 0<=x<=2*CAP
    if kind == 'sense':
        return x in ('min','max')
    if kind == 'roots':
        return (type(x) is list and len(x)<=2*CAP and
                all(type(t) is int and 1<=t<=2*CAP for t in x)
                and x==sorted(set(x)))
    return False


def indices(family,k):
    if not accepts('family',family) or not accepts('degree',k):
        raise ValueError('invalid moment projection')
    if family=='total':
        return [(i,) for i in range(k+1)]
    return [(a,b) for a in range(CAP+1) for b in range(CAP+1)
            if not a*b or a+b<=k]


def report(grid,family,k):
    if not accepts('hitmatrix',grid):
        raise ValueError('expected an 8 by 8 nonnegative integer table')
    out={}
    for idx in indices(family,k):
        out[idx]=sum(grid[i][j]*(comb(i+j,idx[0]) if family=='total' else
                        comb(i,idx[0])*comb(j,idx[1]))
                     for i in range(CAP+1) for j in range(CAP+1))
    return dict(family=family,degree=k,values=list(out.values()))


def exposed(r):
    keys=indices(r['family'],r['degree'])
    if 'keep' in r:
        keys=[idx for idx in keys if 0 in idx or list(idx) in r['keep']]
    if len(keys)!=len(r['values']):
        raise ValueError('wrong observation count')
    return dict(zip(keys,r['values']))


def retain(r,keep):
    if r['family']!='mixed' or not accepts('crosskeys',keep):
        raise ValueError('expected a mixed report and distinct cross terms')
    old=exposed(r)
    if any(tuple(p) not in old for p in keep):
        raise ValueError('missing requested cross term')
    return dict(family='mixed',degree=r['degree'],keep=sorted(keep),
                values=[v for idx,v in old.items() if 0 in idx or list(idx) in keep])


def truncate(r,k):
    if not accepts('degree',k):
        raise ValueError('bad degree')
    if k>r['degree']:
        raise ValueError('cannot restore erased moments')
    f=r['family']
    out=dict(family=f,degree=k,values=[v for idx,v in exposed(r).items()
                                     if 0 in idx or sum(idx)<=k])
    if 'keep' in r:
        out['keep']=[p for p in r['keep'] if sum(p)<=k]
    return out


def problem(r,sense):
    """Expand a report into an X28 LP. The original grid is unavailable."""
    f,k=r['family'],r['degree']
    if not accepts('sense',sense):
        raise ValueError('bad sense')
    keys=exposed(r)
    cells=(list(range(2*CAP+1)) if f=='total' else
           [(i,j) for i in range(CAP+1) for j in range(CAP+1)])
    bounds=[]
    for key,v in zip(keys,r['values']):
        row=([comb(h,key[0]) for h in cells] if f=='total' else
             [comb(i,key[0])*comb(j,key[1]) for i,j in cells])
        bounds.append(dict(id='m'+'_'.join(map(str,key)),row=row,lo=v,hi=v))
    return dict(mode='table',sense=sense,bounds=bounds,target=[1]+[0]*(len(cells)-1))


def dual(r):
    """Learn an inequality from one rational optimum. Transfer needs no solver."""
    if r['family']!='mixed':
        raise ValueError('expected mixed readings')
    y=bound(r,'min')['solution']['certificate']['uses']
    out=[]
    for i,j in exposed(r):
        k=f'm{i}_{j}.'
        v=Q(y.get(k+'lo',0))-Q(y.get(k+'hi',0))
        if v:
            out.append([i,j,str(v)])
    return out


def minor2(r,weights):
    if r['family']!='mixed' or not accepts('dualweights',weights):
        raise ValueError('expected a bivariate inequality')
    fields=exposed(r)
    if any((u,v) not in fields for u,v,_ in weights):
        raise ValueError('unobserved term')
    terms=[(u,v,Q(w)) for u,v,w in weights]
    for i in range(CAP+1):
        for j in range(CAP+1):
            if sum(w*comb(i,u)*comb(j,v) for u,v,w in terms)>int(i==j==0):
                raise ValueError(f'false lower bound at {(i,j)}')
    x=sum(w*fields[u,v] for u,v,w in terms)
    return dict(value=str(x),integer_lower=max(0,-(-x.numerator//x.denominator)))


def bound(r,sense):
    p=problem(r,sense)
    cert=price.solve(p)
    v=price.verify(p,cert)
    if v['status']!='optimal':
        raise ValueError('inconsistent report')
    return dict(value=v['value'],domain='nonnegative rational mass',sense=sense,
                verified=v,solution=cert)


@lru_cache(None)
def polynomial(roots):
    """Return integer coefficients in the binomial basis over common denominator."""
    if not accepts('roots',list(roots)):
        raise ValueError('roots outside support')
    d=prod(roots)
    values=[prod(t-h for t in roots) for h in range(2*CAP+1)]
    if any(v>0 for v in values[1:]):
        raise ValueError('positive away from zero')
    coef=[]
    for _ in range(len(roots)+1):
        coef.append(values[0])
        values=[b-a for a,b in zip(values,values[1:])]
    return tuple(coef),d


def minor(r,roots):
    if r['family']!='total' or len(roots)>r['degree']:
        raise ValueError('need total moments through the declared order')
    coef,d=polynomial(tuple(roots))
    v=Q(sum(a*b for a,b in zip(coef,r['values'])),d)
    return dict(value=str(v),integer_lower=max(0,-(-v.numerator//v.denominator)),
                numerator=list(coef),denominator=d,roots=list(roots))


@lru_cache(None)
def lower_family(k):
    if not accepts('degree',k):
        raise ValueError('unsupported order')
    return tuple(c for c in combinations(range(1,2*CAP+1),k)
                 if k and c[0]==1 and all(c[i+1]==c[i]+1 for i in range(1,k-1,2))
                 and (k%2 or c[-1]==2*CAP))


def best(r):
    """All dual vertices except the zero polynomial. The best value can be negative."""
    if r['family']!='total' or not r['degree']:
        raise ValueError('need at least one total moment')
    return max((minor(r,roots) for roots in lower_family(r['degree'])),
               key=lambda out:Q(out['value']))


def challenge(r,other):
    """Compare every exposed field. Do not silently accept a nearly equal vector."""
    f,k=r['family'],r['degree']
    alt=report(other,f,k)
    if 'keep' in r:
        alt=retain(alt,r['keep'])
    if alt!=r:
        for key,a,b in zip(exposed(r),r['values'],alt['values']):
            if a!=b:
                raise ValueError(f'mismatch at binomial moment {key}: {a} vs {b}')
        raise ValueError('different report')
    return dict(value=other[0][0],domain='integer alternative',matched=len(alt['values']))


def run(code,digest,trace):
    receipt=dict(world='synthetic',program=digest(code))
    for op,*args in code:
        if op=='hitgrid':
            data=args[0]
            receipt['input']=digest(data)
        elif op=='middle':
            from hitrows import grid
            data=grid(*args)
            receipt.update(world=args[2],input=digest([args,data]))
        elif op=='fold':
            import fold
            data=fold.project(data,*args)
        elif op=='report':
            data=report(data,*args)
        elif op=='truncate':
            data=truncate(data,*args)
        elif op=='retain':
            data=retain(data,*args)
        else:
            if op=='tighten':
                import fold
                reading=fold.tighten(data)
            else:
                reading={'minor':minor,'minor2':minor2,'zero':bound,'challenge':challenge}[op](data,*args)
            receipt.update(observation=digest(data),reading=reading)
            if trace:
                receipt['report']=data
    return receipt
