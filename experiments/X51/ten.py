"""Compile a small common witness pool for ten candidate weights."""
from pathlib import Path
from fractions import Fraction
from math import prod,isqrt
from itertools import combinations
import json,sys

from permutation import N0,screen,around

HERE=Path(__file__).resolve().parent
WEIGHTS=('1','2','1/2','-1/2','-2','-3/2','-2/3','-4/3','-3/4','-1')


def build(N):
    goal=58*N//100
    def legal(n):
        return N<2*n and 3*n<2*N and screen(N-n)
    def grid():
        x=isqrt(isqrt(goal))
        pq=list(around(x,x//3))
        pairs=sorted((tuple(sorted(p)) for p in combinations(pq,2)
                      if abs(prod(p)-isqrt(goal))<isqrt(goal)//20),
                     key=lambda p:(abs(prod(p)-isqrt(goal)),p))
        # Find K_{4,4}. For every left pair precompute its allowed right partners.
        links={}
        for i,u in enumerate(pairs):
            if i>=44:
                break
            links[u]=[v for v in pairs if set(u).isdisjoint(v) and legal(prod(u)*prod(v))]
        for left in combinations(links,4):
            used=set(sum(left,()))
            if len(used)!=8:
                continue
            choices=set.intersection(*(set(links[u]) for u in left))
            rest=sorted(v for v in choices if not set(v)&used)
            for right in combinations(rest,4):
                if len(set(sum(right,())))==8:
                    return left,right
        raise ValueError('grid')

    created=[]
    def put(factors):
        if not legal(prod(factors)):
            raise ValueError('row')
        created.append(tuple(sorted(factors)))
        return len(created)-1

    def fill(prefix,count):
        out=[]
        d=prod(prefix)
        for q in around(goal//d,1000000):
            if q not in prefix and legal(d*q):
                out.append(put(prefix+(q,)))
                if len(out)==count:
                    return out
        raise ValueError('fill')

    left,right=grid()
    square={(u,v):put(u+v) for u in left for v in right}
    triple={u:fill(u,4) for u in left+right}
    single={i:fill((i,),4) for u in left+right for i in u}
    balanced=fill((next(around(isqrt(goal),5000)),),40)
    prime=fill((),30)
    def take(clear,count,ids):
        assert len(ids)>=abs(count)
        for i in ids[:abs(count)]:
            clear[0 if count>0 else 1].append(i)
    test={}
    for z in map(Fraction,WEIGHTS[:-1]):
        a,b=z.numerator,z.denominator
        clear=[[],[]]
        chosen=left[:b]+right[:b]
        for u in chosen:
            take(clear,-a-b,triple[u])
            for i in u:
                take(clear,a,single[i])
        take(clear,b*b,[square[u,v] for u in left[:b] for v in right[:b]])
        take(clear,b*b-a*b+a*a,balanced)
        take(clear,-a*(a+b),prime)
        test[str(z)]=[sorted(v) for v in clear]
    size=len(created)
    x=round(goal**.2)
    extra=[[],[]]
    for factors in combinations(around(x,x//5),5):
        if legal(prod(factors)) and min(u*v for u,v in combinations(factors,2))**8>N**3:
            break
    else:
        raise ValueError('quint')
    take(extra,4,prime)
    take(extra,1,[put(factors)])
    for q in factors:
        t=next(around(isqrt(goal//q),5000))
        take(extra,-1,fill((q,t),1))
    test['-1']=extra
    return dict(N=N,stage=size,rows=created,tests=test)


def main():
    failed=[]
    for k in range(1,5):
        try:
            return dict(build(k*N0),failed=failed)
        except ValueError as err:
            failed.append([k,str(err)])
    raise ValueError(failed)


if __name__=='__main__':
    data=main()
    path=HERE/'ten.json'
    raw=json.dumps(data,sort_keys=True,indent=2)+'\n'
    if '--check' in sys.argv:
        assert path.read_text()==raw
    else:
        path.write_text(raw)
    print(data['N'],len(data['rows']),data['failed'])
