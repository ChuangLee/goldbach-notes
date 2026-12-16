"""Exact three-batch checks for d=3 and d=5. Independent of two.py."""
from fractions import Fraction as Q
from itertools import product
from math import comb, prod
from pathlib import Path
import json
import sys


def pairs(m,q,t):
    # Conditional means of two binary responses, with t visible differences.
    # Sum both |a+b| and |a-b| from their four signed probabilities.
    total = 0
    for x in product(range(m),repeat=q):
        a = prod(m-1 if c==0 else -1 for c in x)
        b = prod(m-1 if c==(i<t) else -1 for i,c in enumerate(x))
        total += abs(a+b)+abs(a-b)
    return Q(total, 2*(m-1)**q)


def example(d,m):
    assert d in (3,5)
    C = comb(d,d//2)
    q = d-1
    values = [pairs(m,q,t) for t in range(q+1)]
    assert values==sorted(values)
    z = Q(1,m-1)
    L = values[-1]
    assert L == (7-4*z+z**2 if d==3 else 31-16*z+z**4)
    if d==3:
        a,b = min(Q(1,2),4/(2+L)), Q(1,2)
        two = max(C, 6*L/(6+L))
        lower = max(C, 4*L/(2+L))
    else:
        a=b=Q(1,3)
        two = max(C, 20*L/(30+L))
        lower = C
    rates = [a]*(d-2)+[b,b]
    assert sum(rates)<=m
    full = sum(abs(1-sum(r*v for r,v in zip(rates,mask)))
               for mask in product((0,1),repeat=d))
    # Shared paths after omitting a first- or second-batch address.
    # If at most one response has bias, values[0]*max(rates) suffices.
    early,late = a*max(values[:3]),b*max(values[:2])
    D = max(full,early,late,max(rates)*values[0])
    assert C<=D==lower<=two
    assert (D>C)==(d==3 and m>=5)
    assert (D<two)==((d==3 and m>=5) or (d==5 and m>=17))
    if d==3 and m>=5:
        assert full==early==4-2*a and late<full and D<m
    return dict(d=d,m=m,alpha=str(a),beta=str(b),joint=[str(v) for v in values],
                full=str(full),omit_first=str(early),omit_second=str(late),
                C=C,D3=str(D),D2=str(two),F=str(D/m**d),
                ratio_two=str(Q(m**d)/two),ratio_three=str(m**d/D),
                ratio_full=str(Q(m**d,C)))


if __name__=="__main__":
    cases = [(3,m) for m in (3,4,5,6,10)] + [(5,16),(5,17)]
    result = [example(*args) for args in cases]
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:]==["--write"]:
        path.write_text(json.dumps(result,indent=2)+"\n")
    else:
        assert len(sys.argv)==1 and result==json.loads(path.read_text())
    for row in result:
        print(*(row[key] for key in ("d","m","alpha","D3","F","ratio_two","ratio_three","ratio_full")))
