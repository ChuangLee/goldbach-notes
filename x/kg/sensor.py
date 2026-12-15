"""Design one aggregate reading without a precomputed list of functions.

One categorical key is available at the sensor, before anonymisation.
A single scalar function of that key must work in all requested domains.
Each domain has its own known totals and its own linear reconstruction.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations,chain
from math import gcd,lcm

from quotient import Span,add,number


def normalize(v):
    x=lcm(*(a.denominator for a in v.values()))
    w={k:int(a*x) for k,a in v.items() if a}
    g=gcd(*w.values())
    if not g:
        return {}
    if w[min(w)]<0:
        g=-g
    return {k:w[k]//g for k in sorted(w)}


def lines(rows,category,goal):
    """Split every key indicator into old, obligation and invisible parts."""
    if (not isinstance(rows,dict) or not rows or not isinstance(goal,dict)
            or rows.keys()!=goal.keys() or not isinstance(category,dict)
            or rows.keys()!=category.keys() or any(not isinstance(i,str) or not i for i in rows)
            or any(type(i)!=int for i in category.values())):
        raise ValueError('expected row names and an integer key and target per row')
    old=defaultdict(dict)
    bits=defaultdict(dict)
    for i,row in rows.items():
        if not isinstance(row,dict):
            raise ValueError('expected sparse rows')
        for k,val in row.items():
            if not isinstance(k,str) or not k:
                raise ValueError('invalid measurement')
            x=number(val)
            if x:
                old[k][i]=x
        bits[category[i]][i]=1
    s=Span()
    for k in sorted(old):
        s.insert(k,old[k])
    t={i:v for i,a in goal.items() if (v:=number(a))}
    r,rep=s.reduce(t)
    if not r:
        return dict(free=rep,eq=[],keys=set(bits),a={},rep={})
    s.insert(None,t)
    blocked=defaultdict(dict)
    weights={}
    known={}
    for k in sorted(bits):
        rest,known[k]=s.reduce(bits[k])
        if (a:=known[k].pop(None,0)):
            weights[k]=a
        for i,x in rest.items():
            blocked[i][k]=x
    # A direct change of notation can use the target and old columns which
    # already depend only on the sensor key. Record exactly that subspace.
    raw=Span()
    for name,col in [*old.items(),(None,t)]:
        sample={}
        for k,ids in bits.items():
            v={col.get(i,0) for i in ids}
            if len(v)>1:
                break
            if (x:=v.pop()):
                sample[k]=x
        else:
            raw.insert(name,sample)
    outside=defaultdict(dict)
    for k in bits:
        for i,x in raw.reduce({k:1})[0].items():
            outside[i][k]=x
    return dict(eq=list(blocked.values()),keys=set(bits),a=weights,rep=known,
                outside=list(outside.values()))


def compact(rows):
    """Return a primitive reduced basis with deterministic signs."""
    s=Span()
    for i,row in enumerate(rows):
        s.insert(i,row)
    table={}
    for j,(row,_) in reversed(list(s.pivots.items())):
        v=dict(row)
        for k,p in table.items():
            if k in v:
                add(v,p,-v[k])
        table[j]=v
    return {k:table[k] for k in sorted(table)}


def certificate(lines):
    E=compact(chain.from_iterable(v['eq'] for v in lines))
    out=[]
    distinct=[]
    def modulo(row):
        a=dict(row)
        for j,b in E.items():
            if j in a:
                add(a,b,-a[j])
        return a
    for data in lines:
        if 'free' not in data:
            out.append(normalize(modulo(data['a'])))
            distinct.append([normalize(row) for row in
                             compact(map(modulo,data['outside'])).values()])
    return list(map(normalize,E.values())),out,distinct


def packed(x):
    return [[k,v] for k,v in sorted(x.items())]


def binary(keys,eq,neq,period=None,groups=()):
    """Count and minimize accepted Boolean rules by joining two half-sums."""
    symbols=sorted({k if period is None else k%period for k in keys})
    def merge(row):
        v=defaultdict(int)
        for k,x in row.items():
            v[k if period is None else k%period]+=x
        return v
    tests=[[row] for row in neq]+list(groups)
    matrix=[merge(row) for row in eq+list(chain.from_iterable(tests))]
    ranges=[]
    start=0
    for g in tests:
        ranges.append(range(start,start+len(g)))
        start+=len(g)
    if any(not any(any(matrix[len(eq)+j].values()) for j in ix) for ix in ranges):
        return dict(total=0)
    cols={k:tuple(row[k] for row in matrix) for k in symbols}
    def subsets(xs):
        for r in range(len(xs)+1):
            for sel in combinations(xs,r):
                v=tuple(sum(cols[k][j] for k in sel) for j in range(len(matrix)))
                yield sel,v[:len(eq)],v[len(eq):]
    left=defaultdict(dict)
    mid=len(symbols)//2
    for sel,v,w in subsets(symbols[:mid]):
        count,first=left[v].get(w,(0,sel))
        left[v][w]=count+1,first
    total=0
    best=None
    for sel,v,w in subsets(symbols[mid:]):
        for u,(cnt,first) in left.get(tuple(-x for x in v),{}).items():
            if all(any(w[j]+u[j] for j in ix) for ix in ranges):
                total+=cnt
                candidate=len(first)+len(sel),first+sel
                if best is None or candidate<best:
                    best=candidate
    if not total:
        return dict(total=0)
    return dict(total=total,selected=list(best[1]))


def formula(data,active):
    if 'free' in data:
        rep=data['free']
        f=Fraction()
    else:
        a=sum(data['a'].get(k,0) for k in active)
        f=Fraction(1,a)
        rep={}
        for k in sorted(active):
            add(rep,data['rep'].get(k,{}),-f)
    return dict(gain=str(f),old={k:str(v) for k,v in sorted(rep.items())})


def solve(data):
    if (not isinstance(data,dict) or not {'domains'}<=data.keys()
            or set(data)-{'domains','periods','skip_bits'}
            or not isinstance(data['domains'],list) or not data['domains']
            or type(data.get('skip_bits',False)) is not bool):
        raise ValueError('expected nonempty domains and optional periods, skip_bits')
    trials=[]
    for exp in data['domains']:
        if not isinstance(exp,dict) or set(exp)!={'rows','key','goal'}:
            raise ValueError('each domain requires rows, key and goal')
        trials.append(lines(exp['rows'],exp['key'],exp['goal']))
    periods=data.get('periods',[])
    if (not isinstance(periods,list) or any(type(k)!=int or k<1 for k in periods)
            or len(periods)!=len(set(periods))):
        raise ValueError('expected distinct positive periods')
    keys=sorted(set.union(*(v['keys'] for v in trials)))
    eq,neq,distinct=certificate(trials)
    out=dict(keys=keys,zero=[packed(row) for row in eq],nonzero=[packed(row) for row in neq],
             possible=all(neq),dimension=len(keys)-len(eq),periods=[],
             outside=[list(map(packed,g)) for g in distinct],
             outside_possible=bool(neq) and all(neq) and all(distinct))
    for p in ([None] if not data.get('skip_bits') else [])+sorted(periods):
        result=binary(keys,eq,neq,p)
        result['outside']=binary(keys,eq,neq,p,distinct) if out['outside_possible'] else dict(total=0)
        for option in [result,result['outside']]:
            if not option['total']:
                continue
            active={i for i in keys if (i if p is None else i%p) in option['selected']}
            option['formulas']=[formula(t,active) for t in trials]
            for d,h in zip(data['domains'],option['formulas']):
                for i,row in d['rows'].items():
                    x=sum(Fraction(x)*number(row.get(k,0)) for k,x in h['old'].items())
                    x+=Fraction(h['gain'])*(d['key'][i] in active)
                    if x!=number(d['goal'][i]):
                        raise ArithmeticError('invalid raw-key reconstruction')
        if p is None:
            out['bits']=result
        else:
            out['periods'].append(dict(result,mod=p))
    return out
