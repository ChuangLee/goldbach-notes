"""Maximum disagreement for linear observations with integer row capacities.

Use a maximum-weight basis of rows to minimize the number of free integer
assignments. For those assignments the remaining coordinates are forced.
No theorem about unbounded mixtures is needed to assert a physical pair.
"""
from math import lcm

import ability
from quotient import Span, number


def solve(data,goal):
    if not isinstance(data,dict) or set(data)!={'rows','caps'}:
        raise ValueError('expected rows and caps')
    mat=data['rows']
    if (not isinstance(mat,dict) or not mat or
            any(not isinstance(i,str) or not i or not isinstance(v,dict)
                or any(not isinstance(j,str) or not j for j in v) for i,v in mat.items())
            or any(not isinstance(m,dict) or set(m)!=set(mat) for m in [goal,data['caps']])):
        raise ValueError('expected a goal and capacity for each named row')
    cap={i:ability.natural(x) for i,x in data['caps'].items()}
    t={i:number(x) for i,x in goal.items()}
    rows={i:{k:a for k,v in row.items() if (a:=number(v))} for i,row in mat.items()}
    span=Span()
    fixed=[]
    deps={}
    for i in sorted(mat,key=lambda j:(-cap[j],j)):
        if not cap[i]:
            continue
        if span.insert(i,rows[i]):
            fixed.append(i)
        else:
            deps[i]={j:-v for j,v in span.reduce(rows[i])[1].items()}
    profit={i:t[i]+sum(t[j]*w for j,w in r.items()) for i,r in deps.items()}
    free=sorted(deps,key=lambda i:(-abs(profit[i])*cap[i],i))
    # All arithmetic below uses a separate denominator in each forced coordinate.
    scale={j:lcm(*(r[j].denominator for r in deps.values() if j in r)) for j in fixed}
    delta={i:{j:int(scale[j]*v) for j,v in r.items()} for i,r in deps.items()}
    left={j:sum(abs(r.get(j,0))*cap[i] for i,r in delta.items()) for j in fixed}
    margin=sum(abs(v)*cap[i] for i,v in profit.items())
    bound=margin
    z={j:0 for j in mat}
    best=z.copy()
    optimum=number(0)
    visited=0

    def search(k,score):
        nonlocal margin,visited,optimum,best
        visited+=1
        if score+margin<=optimum:
            return
        if k==len(free):
            if all(z[j]%scale[j]==0 for j in fixed):
                optimum=score
                best={j:v//scale.get(j,1) for j,v in z.items()}
            return
        i=free[k]
        c=cap[i]
        margin-=abs(profit[i])*c
        for j,v in delta[i].items():
            left[j]-=abs(v)*c
        direction=1 if profit[i]>=0 else -1
        for a in range(c*direction,-(c+1)*direction,-direction):
            new=score+a*profit[i]
            if new+margin<=optimum:
                break
            if any(abs(z[j]+v*a)>cap[j]*scale[j]+left[j] for j,v in delta[i].items()):
                continue
            z[i]=a
            for j,v in delta[i].items():
                z[j]+=v*a
            search(k+1,new)
            for j,v in delta[i].items():
                z[j]-=v*a
        margin+=abs(profit[i])*c
        for j,v in delta[i].items():
            left[j]+=abs(v)*c

    search(0,number(0))
    readings={}
    for i,v in best.items():
        if abs(v)>cap[i]:
            raise ArithmeticError('outside box')
        for k,c in rows[i].items():
            readings[k]=readings.get(k,0)+v*c
    if any(readings.values()) or sum(t[i]*v for i,v in best.items())!=optimum:
        raise ArithmeticError('invalid witness')
    bags=[{i:s*a for i,a in best.items() if s*a>0} for s in (1,-1)]
    return dict(diameter=str(optimum),radius=str(optimum/2),worlds=bags,
                values=[str(sum((t[i]*v for i,v in w.items()),number(0))) for w in bags],
                pivot=fixed,free=free,initial_bound=str(bound),visited=visited)
