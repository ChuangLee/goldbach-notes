"""Finite controls. Addresses and multiplication are real, replacement bits synthetic."""
from collections import Counter, defaultdict
from itertools import combinations
from math import isqrt
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent


def sieve(n):
    lp = list(range(n+1))
    for p in range(2, isqrt(n)+1):
        if lp[p] == p:
            for m in range(p*p, n+1, p):
                if lp[m] == m:
                    lp[m] = p
    return lp


def segment(lp, n, shifts):
    left = [x+t for t in shifts for x in (601,613)]
    right = [n-x for x in left]
    assert len(set(left+right))==12 and all(lp[x]==x for x in left+right)
    choices = list(combinations(range(6),3))
    balanced, loose = Counter(), Counter()
    for i in choices:
        for j in choices:
            h=len(set(i)&set(j))
            loose[h]+=1
            if sum(left[k] for k in i)+sum(right[k] for k in j)==3*n:
                balanced[h]+=1
    return dict(shifts=shifts,left=left,right=right,all=dict(sorted(loose.items())),
                keep_sum=dict(sorted(balanced.items())))


def groups(items, key):
    d = defaultdict(list)
    for n in sorted(items):
        d[key(n)].append(n)
    return dict(d)


def trial(lp,n,a,b,blocks):
    start=(n+2)//3
    end=n-start
    assert end**(b-a) < start**b
    interval=range(start,end+1)
    def rough(x):
        return lp[x]**b >= x**a
    def cell(x):
        return ((x-start)*blocks//len(interval),x%30)
    def count(target):
        return sum(n-x in target for x in target)
    ptop={x for x in interval if lp[x]==x}
    pp={x for x in ptop if n-x in ptop}
    # Do not change block, mod 30, the number of prime holes or any composite.
    # Rotate each indicator by one prime address in its cell.
    primelist=groups(ptop,cell)
    shifted={v[(j+1)%len(v)] for v in primelist.values() for j,x in enumerate(v) if x in pp}
    assert Counter(map(cell,shifted))==Counter(map(cell,pp))
    # All possible proper factors lie in this low part. The two palettes
    # omit equally many primes, with every residue total held fixed.
    low=[p for p in range(2,start) if lp[p]==p and p**b<=end**(b-a)]
    buckets=groups(low,lambda p:p%30)
    colors=[{p for v in buckets.values() for p in v[h:len(v)//2*2:2]} for h in (0,1)]
    assert not colors[0]&colors[1]
    assert Counter(x%30 for x in colors[0])==Counter(x%30 for x in colors[1])
    c={x for x in interval if x not in ptop and rough(x)}
    assert all(lp[x//lp[x]]==x//lp[x] and x//lp[x]<start for x in c)
    admissible={x for x in c if lp[x] in colors[0]}
    clear={x for x in admissible if not rough(n-x)}
    quota=Counter(map(cell,pp))
    restore={x for key,v in groups(clear,cell).items() for x in v[:quota[key]]}
    # Original and shifted tables have the very same additions. Directly
    # measure their real centers, even if the prefix quota was too high.
    erased=(ptop-pp)|restore
    control=(ptop-shifted)|restore
    assert Counter(map(cell,erased))==Counter(map(cell,control))
    assert count(erased)==0 and all(n-x not in ptop for x in erased)
    assert count(control)==count(ptop-shifted)
    def raw_gate(high,missing,small):
        # This audit uses only membership, multiplication and order at each
        # queried address (proper factors, repeats allowed for squares).
        return sum((u if small else v) not in missing for x in high
                   for u in range(2,isqrt(x)+1) if x%u==0 for v in [x//u])
    # Equal physical access for the baseline. A gate whose parent is at
    # an admitted prime would reject the same composite.
    aligned=sum(lp[x] not in colors[0] for x in restore)
    permuted=sum(lp[x] not in colors[1] for x in restore)
    assert (aligned,permuted)==(0,len(restore))
    sample=sorted(restore)[:3]
    direct=[raw_gate(sample,m,True) for m in colors]
    assert direct==[0,len(sample)]
    def first(group):
        return min(group) if group else None
    return dict(N=n,tau=[a,b],primes=len(ptop),true_pairs=len(pp),control_pairs=count(control),
                forced_pairs=count(erased),low_omitted_each=len(colors[0]),
                windows=blocks,prime_holes=len(pp),rotation_overlap=len(shifted&pp),
                semiprime=len(c),can_enter=len(admissible),safe=len(clear),filled=len(restore),
                unfilled=len(pp)-len(restore),cross_bad=[aligned,permuted],
                self_bad=[aligned,aligned],joint_bad=[sum(lp[x] not in colors[0]&m for x in restore)
                                                        for m in colors],
                old_with_addresses=[count(erased),count(control)],
                sample=[[x,lp[x],x//lp[x],n-x,lp[n-x]] for x in sample],first_H=first(pp),
                first_pair_surviving_rotation=first({x for x in control if n-x in control}))


def experiment(plan):
    cases=plan["cases"]
    ns=cases["seen"]+cases["holdout"]
    n,left,right=cases["small"]
    lp=sieve(max(ns+[n]))
    result={"balance":[segment(lp,n,s) for s in (left,right)]}
    for f in ("binary","other"):
        par=cases[f]
        result[f]={part:[trial(lp,m,*par["tau"],par["blocks"]) for m in cases[part]]
                   for part in ("seen","holdout")}
    return result


if __name__=="__main__":
    plan=json.loads((HERE/"plan.json").read_text())
    if sys.argv[1:]:
        plan["cases"].update(seen=[],holdout=list(map(int,sys.argv[1:])))
    print(json.dumps(experiment(plan),ensure_ascii=False,indent=1))
