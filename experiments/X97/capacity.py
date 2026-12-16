"""Two available terminal actions. No optimizer is given the desired address."""
from itertools import product
from math import prod
from fractions import Fraction as Q
from pathlib import Path
from tables import solve
import json


def make(t,m):
    assert m>=2 and t>=1
    a,b=[1,-1]+[0]*(m-2),[0]*(m-2)+[1,-1]
    bags=[[],[]]
    for x in product(range(m),repeat=t):
        u,v=prod(a[i] for i in x),prod(b[i] for i in x)
        if not (u or v):
            continue
        for signs in product((-1,1),repeat=2):
            pair=(u or signs[0],v or signs[1])
            for j,s in enumerate((1,-1)):
                bags[j].append(x+tuple(s*y for y in pair))
    return dict(p=bags[0],q=bags[1],budget=t+1)


def check(t,m):
    data=make(t,m)
    r=solve(**data)
    final=r["curve"][-1]
    factor=2-Q(max(4-m,0),2)**t
    assert r["first"]==t+1 and final["adaptive"]=="1"
    assert Q(final["fixed"])*factor==1
    return dict(m=m,t=t,rows=len(data["p"]),F=final["fixed"],A=final["adaptive"],ratio=str(factor))


if __name__=="__main__":
    import sys
    if len(sys.argv)==3:
        print(json.dumps(make(*map(int,sys.argv[1:]))))
    else:
        out=[check(t,m) for t in range(1,6) for m in (2,3,4)]
        path=Path(__file__).with_suffix(".json")
        if sys.argv[1:]==["--write"]:
            path.write_text(json.dumps(out,indent=2)+"\n")
        else:
            assert out==json.loads(path.read_text())
        print("two terminals",[(x["t"],x["ratio"]) for x in out if x["m"]==3])
