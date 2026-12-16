"""Rational layer-by-layer check of the signs and the two endpoint traces."""
from fractions import Fraction as F
from math import comb,factorial,prod
from functools import lru_cache
from pathlib import Path
import json,sys


def parts(n,minimum=1):
    if not n:
        yield ()
    for i in range(minimum,n+1):
        for rest in parts(n-i,i):
            yield (i,)+rest


@lru_cache(None)
def beta_mass(n,j,a):
    # E[ t_i 1_{t_i<a} ] for Dirichlet(a_i) of sum n and a_i=j.
    return F(j,n)*sum(comb(n,h)*a**h*(1-a)**(n-h) for h in range(j+1,n+1))


def layer(n,a):
    out=[0,0,0,0,0,0]
    levels=[[] for _ in range(n)]
    for p in parts(n):
        k=len(p)
        unit=F(n,prod(p)*prod(factorial(p.count(x)) for x in set(p)))
        obs=sum(beta_mass(n,j,a) for j in p)
        D,lam=(-1)**k*unit,-unit
        H=lam*(1-obs/a)
        terms=(D,lam,H,unit,(-1)**k*lam,(-1)**k*H)
        out=[x+y for x,y in zip(out,terms)]
        levels[k-1].append(H)
    assert out==[-int(n==1),-n,((1-a)**n-1)/a,n,int(n==1),a**(n-1)]
    return dict(n=n,totals=[str(x) for x in out],
                H_D_contributions=[str(sum(row)) for row in levels] if n in (2,5,11) else [])


def run():
    ans={}
    for a in [F(1,2),F(2,3),F(5,7)]:
        data=[layer(n,a) for n in range(1,21)]
        ans[str(a)]=[row for row in data if row['n'] in (1,2,5,11,20)]
    return dict(labels=['D','lambda*D','H*D','V','lambda*V','H*V'],
                all_powers_checked=list(range(1,21)),records=ans)


if __name__=='__main__':
    data=run()
    if sys.argv[1:]==['--verify']:
        assert data==json.loads(Path(__file__).with_suffix('.json').read_text())
        print('ok')
    else:
        print(json.dumps(data,indent=2))
