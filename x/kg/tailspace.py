"""Compare two recurring observation languages on genuine P2 row classes.

After finitely many steps every consecutive block of r-h states spans
the same space. Only arithmetic availability in the transient segment
can affect a limiting comparison. See experiments/X51/tail.md.
"""
from fractions import Fraction
from itertools import product
from math import isqrt
from functools import lru_cache

import ability
import continuation
import mixtures
from quotient import Span


def choices(j):
    # odd s for which (3s/2,2s) overlaps (2j+1,2j+3).
    return [s for s in range(j+1,(4*j+6+2)//3) if s%2]


def primes(s):
    for a in range(3,isqrt(s)+1,2):
        if s%a==0:
            yield a
            while s%a==0:
                s//=a
    if s>1:
        yield s


def orbit(x,M):
    """Minimal recurrence of the state itself, with independent initial rows."""
    span=Span()
    vectors=[]
    while span.insert(len(vectors),x):
        vectors.append(x)
        x=continuation.step(x,M)
    _,mix=span.reduce(x)
    return vectors,min(mix,default=len(vectors)),mix


def solve(data):
    fields={'start','move','outputs','left','right'}
    if not isinstance(data,dict) or set(data) not in (fields,fields|{'cost'}):
        raise ValueError('expected start, move, outputs, left, right and optional cost')
    outputs=continuation.cols(data['outputs'])
    x=continuation.vector(data['start'])
    M=continuation.cols(data['move'])
    cost=continuation.mapping(data.get('cost',{}))
    left,right=map(lambda a:ability.names(a) if a!=[] else [],(data['left'],data['right']))
    names=set(left)|set(right)|set(cost)
    if not names<=outputs.keys() or set(left)&set(cost) or not right:
        raise ValueError('unknown, empty or repeated read')
    if cost and len(right)!=1:
        raise ValueError('pricing is for one target')
    V,h,rec=orbit(x,M)
    r=len(V)
    opts=[choices(j) for j in range(h)]
    P=sorted({p for os in opts for s in os for p in primes(s)})
    # Group residue cells by the observed *support*, not by a frequency model.
    cases={}
    for mask in product([False,True],repeat=len(P)):
        divisible=[p for p,bit in zip(P,mask) if bit]
        weight=Fraction(1)
        for p,bit in zip(P,mask):
            weight*=Fraction(1 if bit else p-1,p)
        early=tuple(j for j,os in enumerate(opts)
                    if any(all(s%p for p in divisible) for s in os))
        item=cases.setdefault(early,dict(masks=[],mass=Fraction()))
        item['mass']+=weight
        item['masks'].append(divisible)
    dense={s:Fraction() for s in ('equal','left','right','incomparable')}
    prices={}
    results=[]

    @lru_cache(None)
    def report(j):
        return {k:mixtures.value(y,V[j] if r else {}) for k,y in outputs.items() if k in names}

    for early,case in cases.items():
        rows=list(early)+list(range(h,r))
        if not rows:
            rows=[0]  # All accessible states are zero. Zero is always available.
        def solve_for(base,k,prices):
            mat={str(j):continuation.coded({s:report(j)[s] for s in [*base,*prices]})
                 for j in rows}
            target={str(j):str(report(j)[k]) for j in rows}
            return mixtures.solve(dict(rows=mat,known=base,cost=prices),target)
        def reduce_to(base,other):
            formulas={}
            for k in other:
                if k in base:
                    formulas[k]={k:'1'}
                    continue
                plan=solve_for(base,k,{})
                if not plan['possible']:
                    return dict(possible=False,target=k,template=plan['cuts'][-1])
                formulas[k]=plan['formula']
            return dict(possible=True,formula=formulas)
        forward=reduce_to(left,right)
        back=reduce_to(right,left)
        s=(('equal' if back['possible'] else 'left') if forward['possible']
           else ('right' if back['possible'] else 'incomparable'))
        dense[s]+=case['mass']
        row=dict(early=list(early),weight=str(case['mass']),divides=case['masks'],kind=s,
                 left_to_right=forward,right_to_left=back)
        if cost:
            plan=solve_for(left,right[0],cost)
            key=('none' if not plan['possible'] else
                 str(len(plan['query']))+'/'+str(plan['load']))
            prices[key]=prices.get(key,Fraction())+case['mass']
            row['upgrade']=plan
        results.append(row)
    if sum(dense.values())!=1:
        raise ArithmeticError('lost a prime cell')
    return dict(rank=r,transient=h,recurrence=[[i,str(a)] for i,a in sorted(rec.items())],
                tail_block=r-h,support=opts,primes=P,cells=results,
                density={k:str(a) for k,a in dense.items()},
                price={k:str(a) for k,a in prices.items()},
                scope='P2, independent 0/1 selections. Templates use the full abstract tail. '
                'Shift the basis to a populated block before constructing integer rivals.')
