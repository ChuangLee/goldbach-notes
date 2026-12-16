"""Independent point values by explicit enumeration of compositions."""
from fractions import Fraction as F
from math import comb, factorial, prod
from itertools import combinations
import json
from random import Random
from cap_eta import CERTIFIED, chart, approximate, signed_peak, examples

e=F(1,20)
D,previous=examples[1]

def R_values(t):
    k=len(t)
    val=[[F(0)]+[x*sum((-1)**r*comb(j,r)*max(0,x-r*D-(j-r)*e)**(j-1)
                         for r in range(j+1) if x>r*D+(j-r)*e)
                    /factorial(j) for j in range(1,10-k)] for x in t]
    v=[F(0)]*9
    for n in range(max(k,4),9):
        for cuts in combinations(range(1,n),k-1):
            idx=(0,)+cuts+(n,)
            v[n]+=factorial(n)*prod(val[i][idx[i+1]-idx[i]] for i in range(k))
    return v

def numerator(t,A):
    return sum(a*x for a,x in zip(A,R_values(t)))

def test():
    rng=Random(91231)
    cases=0
    peak=numerator([F(1)],CERTIFIED)
    assert peak==signed_peak(D,CERTIFIED,e)
    for k in range(2,9):
        for m in range(4):
            for V in chart(k,D,m):
                u,err=approximate(V,D,CERTIFIED,e,k)
                for l in range(3):
                    a=[rng.randint(1,17) for _ in V]
                    point=[sum(j*w for j,w in zip(col,a))/sum(a) for col in zip(*V)]
                    value=abs(numerator(point,CERTIFIED))
                    assert value<=u+err and value*10000<=9999*peak
                    cases+=1
    oldpeak=numerator([F(1)],previous)
    levels=[(F(i,400),F(1)-F(i,400)) for i in range(21,200)]
    ratio,point=max((abs(numerator(t,previous)/oldpeak),t) for t in levels)
    assert ratio>1
    return dict(samples=cases,peak=str(peak),negative_control=dict(
        previous_coeff=previous,cutoff=str(e),point=list(map(str,point)),
        relative_density=str(ratio)))
if __name__=="__main__":
    print(json.dumps(test(),indent=2))
