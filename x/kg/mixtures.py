"""Compile a linear decision over ALL mixtures by inventing joint reads.

A row table contains public measurements and candidate measurements, not
the hidden multiplicities. For every missing linear decision, generate a
pair of nonnegative integer mixtures. Find a minimum panel against all
pairs so far. Terminate at a formula, or a pair no action can separate.
"""
from fractions import Fraction
from math import gcd, lcm

import ability
import panel
from quotient import number, Span


def columns(data):
    if (not isinstance(data,dict) or not {'rows','known'}<=data.keys()
            or set(data)-{'rows','known','cost','cross'}):
        raise ValueError('expected rows, known and optional cost, cross')
    ids=ability.names(data['known']) if data['known']!=[] else []
    cost=data.get('cost',{})
    if not isinstance(cost,dict) or set(cost)&set(ids):
        raise ValueError('cost must give new questions')
    if not all(isinstance(k,str) and k for k in cost):
        raise ValueError('questions require names')
    fees={k:ability.natural(cost[k]) for k in sorted(cost)}
    base={k:{} for k in ids}
    menu={k:{} for k in sorted(cost)}
    rows=data['rows']
    if not isinstance(rows,dict) or not rows:
        raise ValueError('expected named rows')
    readings={**base,**menu}
    for i,cols in rows.items():
        if (not isinstance(i,str) or not i or not isinstance(cols,dict)
                or not cols.keys()<=readings.keys()):
            raise ValueError('unexpected measurement on row')
        for k,v in cols.items():
            a=number(v)
            if a:
                readings[k][i]=a
    cross=data.get('cross',[])
    if not isinstance(cross,list):
        raise ValueError('expected cross families')
    for r in cross:
        if not isinstance(r,list) or len(r)!=2 or not isinstance(r[1],dict):
            raise ValueError('expected [source name,other sources with prices]')
        a,b=r
        if not isinstance(a,str) or a not in base or not b.keys()<=base.keys():
            raise ValueError('both cross factors must already be present as marginal reports')
        for f,price in sorted(b.items()):
            k=ability.token([a,f])
            if k in fees or k in base:
                raise ValueError('repeated cross term')
            fees[k]=ability.natural(price)
            menu[k]={i:base[a][i]*x for i,x in base[f].items() if i in base[a]}
    return base,menu,fees


def value(col,vec):
    return sum((vec.get(i,0)*x for i,x in col.items()),Fraction())


def solve(data,goal):
    old,new,cost=columns(data)
    if not isinstance(goal,dict) or goal.keys()!=data['rows'].keys():
        raise ValueError('expected a value on every row')
    target={i:a for i,x in goal.items() if (a:=number(x))}
    cuts=[]
    masks={k:0 for k in new}
    while True:
        names,calls=panel.cover(list(masks.values()),list(masks),len(cuts),list(cost.values()))
        span=Span()
        used={**old,**{k:new[k] for k in names}}
        for k,v in used.items():
            span.insert(k,v)
        rest,mix=span.reduce(target)
        if not rest:
            if any(sum(c*used[k].get(i,0) for k,c in mix.items())!=target.get(i,0)
                   for i in data['rows']):
                raise ArithmeticError('inconsistent synthesis')
            return dict(possible=True,query=names,load=sum(cost[k] for k in names),
                        formula={k:str(a) for k,a in mix.items()},cuts=cuts,
                        rank=len(span.pivots),tests=len(new),cover_states=calls)
        pivot=min(rest)
        z={pivot:1/rest[pivot]}
        for j,(row,_) in reversed(list(span.pivots.items())):
            z[j]=-sum(v*z.get(k,0) for k,v in row.items() if k!=j)
        d=lcm(*(a.denominator for a in z.values()))
        g=gcd(*(int(d*a) for a in z.values()))
        delta={j:int(a*d)//g for j,a in z.items() if a}
        if any(value(v,delta) for v in used.values()) or not value(target,delta):
            raise ArithmeticError('invalid annihilator')
        bags=[{i:s*w for i,w in delta.items() if s*w>0} for s in (1,-1)]
        bit=1<<len(cuts)
        hit=[k for k,v in new.items() if value(v,delta)]
        cuts.append(dict(tried=names,worlds=bags,scores=[str(value(target,b)) for b in bags],
                         separates=hit))
        if not hit:
            return dict(possible=False,cuts=cuts,tests=len(new))
        for k in hit:
            masks[k]|=bit
