"""All Boolean monomials checked for the lag example in LOSS.md."""
from collections import Counter
from itertools import product
from math import prod
import json


def bits(n):
    return list(product((0,1), repeat=n))


def f(y):
    return int(y in ((0,0,0),(0,1,1),(1,0,0)))


def e(y):
    return int(y==(1,1,0))


def top(values):
    return sum((-1)**sum(k)*v for k,v in zip(bits((len(values)-1).bit_length()),values))


def degree(values):
    """Subset Mobius transform."""
    v=list(values)
    for i in range((len(v)-1).bit_length()):
        bit=1<<i
        for j in range(len(v)):
            if bit&j:
                v[j]-=v[j^bit]
    return max((j.bit_count() for j,x in enumerate(v) if x),default=-1)


def lift(preset):
    outputs=[]
    for v in bits(6):
        y,z=v[:3],v[3:]
        # For signed, a projected b in a monomial means its signed first
        # moment. Take the product signed kernel on the two separate slots.
        a,b={"local":(0,0),"borrow":(z[0],0),"signed":(-1,-1)}[preset]
        s,t=f(y)+e(y)*a,f(z)+e(z)*b
        outputs.append(y+(s,)+z+(t,))
    hist=Counter()
    for key in bits(8):
        d=degree([prod(x for x,t in zip(v,key) if t) for v in outputs])
        hist[d-sum(key)]+=1
    return dict(top_product=top([r[3]*r[7] for r in outputs]),max_overhead=max(hist),
                monomials=sum(hist.values()),counts=sorted(hist.items()))


def run():
    out={k:lift(k) for k in ("local","borrow","signed")}
    assert [out[k]["max_overhead"] for k in out]==[4,3,2]
    assert [out[k]["top_product"] for k in out]==[1,0,0]
    Y=bits(3)
    assert top(list(map(f,Y)))==top(list(map(e,Y)))==1
    assert top([y[0]*f(y) for y in Y])==-1
    assert degree([f(y)-e(y) for y in Y])==2
    for a,b in product((0,1),repeat=2):
        assert top([(f(y)+a*e(y))*(f(z)+b*e(z)) for y in Y for z in Y])==1+a+b+a*b
    # Relabel the old-coordinate order and the flexible address together.
    # The first-coordinate rule will not transfer blindly to every bit.
    test=[top([(f(y)+z[j]*e(y))*f(z) for y in Y for z in Y]) for j in range(3)]
    assert test==[0,2,2]
    out.update(one_local_lag=2,one_signed_lag=1,swapped_selector_top=test,
               top_coefficients={"f":1,"e":1,"first_bit_times_f":-1})
    return out


if __name__=="__main__":
    print(json.dumps(run(),sort_keys=True,indent=1))
