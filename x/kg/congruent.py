"""Synthesize a progression of queries from two marginal supports.

For an addition experiment s = x+y the worst visible residue at modulus q
scores q * min_{y possible} count_x(s-y) / total_x. Combine improved
projections on coprime moduli. The score is a proposal, never a certificate.
"""
from fractions import Fraction
from math import gcd


def length(lo,hi,d,a):
    return (hi-a)//d-(lo-1-a)//d


def compose(d,a,m,b):
    if gcd(d,m)!=1:
        raise ValueError('dependent moduli')
    return d*m,a+d*(((b-a)*pow(d,-1,m))%m)


def solve(data,p=None):
    if p not in (None,{'view':'support'}) or not isinstance(data,dict) or set(data)!={'range','minimum','profiles'}:
        raise ValueError('expected range, minimum and profiles')
    lo,hi,d,a=data['range']
    n=data['minimum']
    if (not all(type(k) is int for k in [lo,hi,d,a,n]) or not 0<=a<d or n<1
            or length(lo,hi,d,a)<n):
        raise ValueError('invalid initial progression')
    options=[]
    counts=None
    seen=set()
    cells=0
    for m,A,B in data['profiles']:
        if (type(m) is not int or m<2 or m in seen or len(A)!=m or len(B)!=m
                or any(type(v) is not int or v<0 for v in A+B)
                or min(sum(A),sum(B))<=0):
            raise ValueError('invalid residue profile')
        if counts is not None and counts!=(sum(A),sum(B)):
            raise ValueError('inconsistent snapshot totals')
        counts=sum(A),sum(B)
        seen.add(m)
        if gcd(m,d)!=1:
            continue
        sites=[r for r,u in enumerate(A) if u]
        if p:
            B=[int(v>0) for v in B]
        cells+=m*len(sites)
        score,b=max((min(B[(s-y)%m] for y in sites),-s) for s in range(m))
        if score*m>sum(B):
            options.append((m,-b,Fraction(score*m,sum(B))))
    options.sort()
    best=(Fraction(1),-d,-a,[])
    trials=0
    def extend(i,h,t,score,path):
        nonlocal best,trials
        key=(score,-h,-t,path)
        if key[:3]>best[:3]:
            best=key
        for j in range(i,len(options)):
            m,b,local=options[j]
            trials+=1
            if gcd(h,m)!=1:
                continue
            u,r=compose(h,t,m,b)
            if length(lo,hi,u,r)>=n:
                extend(j+1,u,r,score*local,path+[[m,b]])
    extend(0,d,a,Fraction(1),[])
    gain,h,t,program=best
    return dict(range=[lo,hi,-h,-t],length=length(lo,hi,-h,-t),program=program,
                profiles=[[m,b,[r.numerator,r.denominator]] for m,b,r in options],
                estimate=[gain.numerator,gain.denominator],cost=dict(scores=cells,trials=trials))


def certify(data,p=None):
    """Exact lower bound for any subset with known cardinality in each class.

    Count mandatory distinct covered positions, allowing overlapping probes.
    Each row groups positions which have identical answers to all probes.
    """
    if (not isinstance(data,dict) or set(data)!={'classes','cells','order'} or p is not None):
        raise ValueError('expected classes, cells and order')
    counts,cells,order=(data[k] for k in ('classes','cells','order'))
    if (not isinstance(counts,dict) or not counts or any(type(n) is not int or n<0
            or not isinstance(k,str) for k,n in counts.items())
            or not isinstance(order,list) or not all(isinstance(k,str) for k in order)
            or len(set(order))!=len(order)):
        raise ValueError('expected counts and distinct probe names')
    rank={k:i for i,k in enumerate(order)}
    free=dict.fromkeys(counts,0)
    first=[{} for _ in order]
    for a,links,n in cells:
        if (a not in counts or type(n) is not int or n<0 or not isinstance(links,list)
                or any(k not in rank for k in links)):
            raise ValueError('unknown address class or probe')
        free[a]+=n
        if links:
            t=min(map(rank.get,links))
            first[t][a]=first[t].get(a,0)+n
    if any(free[a]<n for a,n in counts.items()):
        raise ValueError('infeasible class totals')
    excess=0
    claimed=[]
    for row in first:
        for a,n in row.items():
            excess+=max(0,n-max(0,free[a]-counts[a]))
            free[a]-=n
        claimed.append(excess)
    return dict(guaranteed=claimed,first=next((i+1 for i,n in enumerate(claimed) if n),None),
                uncovered=free)
