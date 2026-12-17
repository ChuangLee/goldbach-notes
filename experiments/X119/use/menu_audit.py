"""Audit MENU by residue classes and analytic marginal probabilities.
Standalone. Run python3 -B menu_audit.py [path/to/menu.json] to check reported data.
"""
from collections import Counter
from itertools import product
from fractions import Fraction
from pathlib import Path
from math import gcd
import json
import sys


def residues(n):
    # Each residue's size on the exact interval in MENU.
    period = 4*3*5*7*11
    count = Counter()
    for r in range(period):
        if gcd(6,r*(n-r)) != 1:
            continue
        s = 1 if (n-r)%4 == 1 else -1
        def small(t):
            return next((j for j,p in enumerate((5,7,11)) if t%p == 0),None)
        i,j = small(r),small(n-r)
        if i is None or j is None:
            continue
        how = (n//2-1-r)//period-(n//3-1-r)//period
        if how:
            count[s,i,j]+=how
    return count


def max_bias(rows):
    # Complete deterministic two-question fields, allowing repetition, with
    # the second field chosen separately on each possible first answer.
    def payoff(w,depth):
        if not depth:
            return abs(sum(w.values()))
        return max(sum(payoff({r:v for r,v in w.items() if r[i]==a},depth-1)
                       for a in {r[i] for r in w}) for i in range(len(next(iter(w)))))
    return payoff(rows,2)


def audit(n):
    w=residues(n)
    if n==197722:
        admissible={(0,1),(0,2),(1,0),(1,1),(2,0)}
        assert set(w)=={(s,i,j) for i,j in admissible for s in (-1,1)}
        rows={(s,i,j):(-s,1,s)[i] for s,i,j in w}
        hard={r:v for r,v in rows.items() if r[1:] in {(0,1),(2,0)}}
        for i in range(3):
            for a in {r[i] for r in hard}:
                assert sum(v for r,v in hard.items() if r[i]==a)==0
        bias=min(Fraction(rows[s,i,j]*(s*(1 if j==0 else -1)+2*(i==1)),3)
                 for s,i,j in rows)
        assert (1+bias)/2==Fraction(2,3)
        return dict(N=n,records=sum(w.values()),old_worst="1/2",new_guarantee="2/3")
    assert len(w)==12 and all(i!=j for s,i,j in w)
    rows={a+b:a[0]*(1 if b[1]==a[1] else -1)
          for a,b in product(w,repeat=2) if (b[1]-a[1])%3 in (0,1)}
    assert len(rows)==96 and max_bias(rows)==0
    natural=total=0
    for (s,i,j,t,z,k),answer in rows.items():
        u=s*(1 if j==0 else -1)
        v=s*(1 if j==1 else -1)
        first=[(s+u)//2,(s+v)//2,-(u+v)//2]
        second=[(1 if i==(p+2)%3 else -1)+2*(1-(z-p-1)%3) for p in range(3)]
        assert Fraction(answer*sum(a*b for a,b in zip(first,second)),9)==Fraction(1,9)
        mass=w[s,i,j]*w[t,z,k]
        total+=mass
        natural+=mass*(answer==(s if z==0 else -s))
    assert 9*natural>5*total
    return dict(N=n,records=sum(w.values()),old_worst="1/2",new_guarantee="5/9",
                physical_old_s_z0=[natural,total])


data=[audit(n) for n in (131358,2**20,197722)]
if len(sys.argv)>1:
    reports=json.loads(Path(sys.argv[1]).read_text())
    assert len(reports)==len(data)
    for a,b in zip(data,reports):
        assert a["N"]==b["N"]
        assert residues(a["N"])==Counter({tuple(c[:3]):c[-1] for c in b["counts"]})
        if "physical_old_s_z0" in a:
            for name in ("old_worst","new_guarantee","physical_old_s_z0"):
                assert a[name]==b[name]
        else:
            assert a["old_worst"]==b["one_question_old"]
            assert a["new_guarantee"]==b["one_question_new"]
print(json.dumps(data,indent=2))
