"""Jointly realizable variations after selected triangular marginal reads.

Hidden nonnegative integer counts x <= caps.  Readout y = U x where U
is integral upper triangular with unit diagonal. The target is one x_i.
A single extra query reveals one as yet unread y_j. No rank surrogate.
"""
from collections import defaultdict

import ability


def system(data):
    if (not isinstance(data,dict) or not {'caps','known','matrix'}<=data.keys()
            or set(data)-{'caps','known','matrix','target'} or not isinstance(data['caps'],list)
            or not data['caps']):
        raise ValueError('expected caps, known, matrix and optionally target')
    caps=list(map(ability.natural,data['caps']))
    n=len(caps)
    target=ability.natural(data.get('target',0))
    known=data['known']
    if (not isinstance(known,list) or not all(type(i)==int and 0<=i<n for i in known)
            or len(known)!=len(set(known)) or target>=n):
        raise ValueError('invalid target or known row list')
    matrix=data['matrix']
    if matrix=='divisors':
        U=[{j-1:1 for j in range(i,n+1,i)} for i in range(1,n+1)]
    elif matrix=='subsets':
        if n&(n-1):
            raise ValueError('a subset table must have power of two length')
        U=[]
        for i in range(n):
            row={i:1}
            j=n-1-i
            while j:
                row[j|i]=1
                j=(j-1)&(n-1-i)
            U.append(row)
    elif (isinstance(matrix,list) and len(matrix)==n and all(
            isinstance(row,list) and len(row)==n and all(type(x)==int for x in row)
            and row[i]==1 and not any(row[:i]) for i,row in enumerate(matrix))):
        U=[{j:y for j,y in enumerate(row) if y} for row in matrix]
    else:
        raise ValueError('expected divisors, subsets, or unit upper triangular integer matrix')
    return caps,set(known),target,U


def inverse(U):
    # Solve x_i = y_i - sum_{j>i} U_ij x_j from the last row.
    V=[None]*len(U)
    for i in reversed(range(len(U))):
        row=defaultdict(int)
        row[i]=1
        for j,z in U[i].items():
            if i!=j:
                for k,c in V[j].items():
                    row[k]-=z*c
        V[i]={k:v for k,v in row.items() if v}
    return V


def apply(U,x):
    return [sum(c*x[j] for j,c in row.items()) for row in U]


def curve(weights):
    order=sorted((j for j,v in weights.items() if v),key=lambda j:(-weights[j],j))
    path=[sum(weights.values())]
    for j in order:
        path.append(path[-1]-weights[j])
    return dict(order=order,diameter=path)


def solve(data,tighten=True):
    caps,known,k,U=system(data)
    V=inverse(U)
    # Coordinates with zero target coefficient cannot reduce the witness
    # family, in which every such report remains fixed.
    active={j:v for j,v in V[k].items() if j not in known}
    cols={j:{} for j in active}
    for i,row in enumerate(V):
        for j,c in row.items():
            if j in active:
                cols[j][i]=c
    widths={j:sum(abs(c)*caps[i] for i,c in U[j].items()) for j in range(len(U)) if j not in known}
    limits=[]
    if tighten:
        # Known answers have difference zero. Include even unknown reports
        # with zero target coefficient when bounding cancellation at a site.
        for i,row in enumerate(V):
            total=caps[i]+sum(abs(c)*widths.get(j,0) for j,c in row.items())
            for j in sorted(row):
                if j in known:
                    continue
                r=abs(row[j])
                new=total//r-widths[j]
                if new<widths[j]:
                    limits.append([i,j,widths[j],new])
                    total-=r*(widths[j]-new)
                    widths[j]=new
    possible={j:min([widths[j]]+[caps[i]//abs(c) for i,c in col.items()])
              for j,col in cols.items()}
    # Simultaneous independent range, no contention allowed between axes.
    # The greedy packing only supplies a lower bound when capacity binds.
    free=caps.copy()
    shift=[0]*len(caps)
    demand=[0]*len(caps)
    size={}
    for j in sorted(cols,key=lambda j:(-abs(active[j]),len(cols[j]),j)):
        col=cols[j]
        t=min([widths[j]]+[free[i]//abs(c) for i,c in col.items()])
        size[j]=t
        for i,c in col.items():
            demand[i]+=abs(c)*widths[j]
            free[i]-=abs(c)*t
            shift[i]+=max(0,-c)*t
    hi=curve({j:abs(active[j])*widths[j] for j in active})
    lo=curve({j:abs(active[j])*size[j] for j in active})
    dimensions=[[j,active[j],widths[j],possible[j],size[j]] for j in sorted(active)]
    return dict(target=k,axes=dimensions,offset=shift,read=apply(U,shift),limits=limits,
                full=hi==lo,upper=hi,lower=lo,
                contention=[[i,d,caps[i]] for i,d in enumerate(demand) if d>caps[i]])


def realize(data,report,values):
    caps,known,k,U=system(data)
    moves={j:t for j,v,h,b,t in report['axes']}
    y=report['read'].copy()
    if not isinstance(values,dict) or not all(type(j)==int and j in moves and type(v)==int
            and 0<=v<=moves[j] and j not in known for j,v in values.items()):
        raise ValueError('increments outside the witness box')
    for j,v in values.items():
        y[j]+=v
    x=apply(inverse(U),y)
    if any(not 0<=v<=h for v,h in zip(x,caps,strict=True)) or apply(U,x)!=y:
        raise ValueError('infeasible hidden table')
    return x


def rivals(data,report,fixed=()):
    # Two corners remain after the extra reports in 'fixed' returned
    # their offset values. This path also exists for adaptive algorithms.
    return [realize(data,report,{j:t for j,c,w,u,t in report['axes']
                if c*sign>0 and j not in fixed}) for sign in (1,-1)]

def exact(data,limit=200000):
    """Small finite decision problem. Return the exact adaptive diameter.

    The unread outputs must be private counts. Only the overfull constraints
    require enumerating shifts. All other known reports can be fixed, at
    once, so as to leave the entire box possible.
    """
    from functools import lru_cache
    from itertools import product
    from math import prod
    caps,known,k,U=system(data)
    V=inverse(U)
    cols=[j for j,c in enumerate(caps) if j not in known and c]
    if any(len(U[j])!=1 for j in range(len(U)) if j not in known):
        raise ValueError('unread outputs must be private coordinates')
    limit=ability.natural(limit)
    pos={j:i for i,j in enumerate(cols)}
    shifts=[]
    nominal=[]
    for i,row in enumerate(V):
        active=[(pos[j],a) for j,a in row.items() if j in pos]
        low=sum(min(0,a)*caps[cols[t]] for t,a in active)
        high=sum(max(0,a)*caps[cols[t]] for t,a in active)
        nominal.append(-low)
        if high-low>caps[i]:
            shifts.append((i,active,range(caps[i]-high,-low+1)))
    size=prod(caps[j]+1 for j in cols)
    scenarios=prod(len(r) for i,f,r in shifts)
    if size*scenarios>limit or len(cols)>14:
        raise ValueError('too many private assignments or shifts, use the box bounds')
    points=list(product(*(range(caps[j]+1) for j in cols)))
    effect=[sum(V[k].get(j,0)*x[t] for t,j in enumerate(cols)) for x in points]
    budget=sum(j in V[k] for j in cols)

    @lru_cache(None)
    def minimax(states):
        if len(states)==1:
            return (0,)*(budget+1)
        a=[effect[i] for i in states]
        diameter=max(a)-min(a)
        best=[diameter]*(budget+1)
        if diameter:
            for t in range(len(cols)):
                children=defaultdict(list)
                for i in states:
                    children[points[i][t]].append(i)
                if len(children)==1:
                    continue
                answers=[minimax(tuple(v)) for v in children.values()]
                for q in range(1,budget+1):
                    best[q]=min(best[q],max(ch[q-1] for ch in answers))
        return tuple(best)

    worst=[-1]*(budget+1)
    evidence=[]
    cases=0
    for chosen in product(*(r for i,f,r in shifts)):
        states=tuple(j for j,x in enumerate(points)
                     if all(0<=c+sum(a*x[t] for t,a in row)<=caps[i]
                            for (i,row,r),c in zip(shifts,chosen)))
        if not states:
            continue
        cases+=1
        values=minimax(states)
        improves=[q for q,w in enumerate(values) if w>worst[q]]
        if improves:
            z=nominal.copy()
            for (i,row,r),v in zip(shifts,chosen):
                z[i]=v
            for q in improves:
                worst[q]=values[q]
            base=apply(U,z)
            evidence.append(dict(known=[[i,base[i]] for i in sorted(known)],
                                 prices=improves,diameter=values,worlds=len(states)))
    if not cases or worst[-1]!=0:
        raise ArithmeticError('failed to realize a board')
    return dict(diameter=worst,private=cols,assignments=size,shifts=scenarios,cases=cases,
                decisions=minimax.cache_info().currsize,witnesses=evidence)
