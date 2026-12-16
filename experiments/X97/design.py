"""Finite experiments from a list of worlds and the Boolean readings allowed on each.
All-zero is the missing world. The public constant 1 is appended to each signature.
Run from the repository root. No dependencies outside the standard library.
"""
from fractions import Fraction as F
from pathlib import Path
from functools import reduce
from itertools import combinations, combinations_with_replacement, product
from operator import xor
import json
import sys

from tables import ROOT, real_bags, solve


def linear(a):
    return reduce(xor, a, 0)


def subspace(cols):
    """Largest punctured linear subspace of the nonzero signatures (integer bitsets)."""
    seen = set()
    best = ()
    def grow(space):
        nonlocal best
        tag = tuple(sorted(space))
        if tag in seen:
            return
        seen.add(tag)
        if len(space) > len(best):
            best = tag
        for x in sorted(cols-space):
            coset = {x ^ v for v in space}
            if coset <= cols:
                grow(space | coset)
    grow({0})
    return list(best[1:])


def square(items):
    """Independent lower bound from contracted multisets. Do not use the flat criterion."""
    # The row sum along each lambda with lambda(target)=1 is another expression
    # of target and so uses >=3 cells. It suffices to find a violated contraction.
    dim = max(items).bit_length()
    supports = sorted({sum((1-(x & a).bit_count()%2)<<i for i,x in enumerate(items))
                       for a in range(1<<dim)},key=int.bit_count)
    tests = [[(s>>i)&1 for i in range(len(items))] for s in supports]
    report = {}
    for k in (1,3,5,7):
        tried = kept = 0
        for I in combinations_with_replacement(range(len(items)),k):
            tried += 1
            if linear(items[i] for i in I):
                continue
            if all(sum(row[i] for i in I)>=3 for row in tests):
                kept += 1
        report[k] = [tried,kept]
    return report


def price(rows, audit=False):
    """Short dictionaries. Returns witnesses when the advertised hypotheses hold."""
    U = {sum(int(b)<<j for j,b in enumerate(r)) for r in rows}-{0}
    items=sorted(U)
    if not items or len(items)>26:
        raise ValueError("small dictionaries only (1..26 distinct non-target signatures)")
    if any(len(r)!=len(rows[0]) or set(r)-{0,1} for r in rows):
        raise ValueError("equal-width binary rows required")
    triple=next((list(S) for S in combinations(items,3) if linear(S)==0),None)
    flat=subspace(U)
    dim=(len(flat)+1).bit_length()-1
    result=dict(nonzero=items, dimension=dim, flat=flat)
    if triple:
        # A constant column, no target, a 3-term witness. Thus no 1- or 2-term solution.
        cells=[(x,x) for x in flat] if dim==3 else list(product(triple,repeat=2))
        if dim>3:
            line={0}
            for x in flat:
                line |= {x^a for a in line}
                if len(line)==8:
                    break
            cells=[(x,x) for x in sorted(line-{0})]
        width=len(rows[0])+1
        def tensor(a,b):
            return sum(b<<(i*width) for i in range(width) if (a>>i)&1)
        assert linear(tensor(1+2*x,1+2*y) for x,y in cells)==1
        result["F2"]=dict(one=3, two=len(cells), certificate=triple,cells=cells)
        if audit and len(items)<=16:
            tests=square(items)
            assert all(not y for k,(n,y) in tests.items() if k<len(cells))
            result["contract"]=tests
    # Dual affine functional is (b+1-2|x|)/(b-1) for 1<=|x|<=b.
    b=max(x.bit_count() for x in items)
    full=next((x for x in items if x.bit_count()==b and all((1<<i) in U
               for i in range(x.bit_length()) if (x>>i)&1)),None)
    if full is not None and b>1:
        m=F(b+1,b-1)
        result["R"]=dict(one=str(m),two=str(m*m),full=full,max_weight=b)
    return result


def erase(t):
    """Secondary experiment. Infer the smallest address deletion producing a gain."""
    labels=t["labels"]
    trials=[]
    for count in range(len(labels)+1):
        for cover in combinations(range(len(labels)),count):
            kept=[j for j in range(len(labels)) if j not in cover]
            p,q=[[[row[j] for j in kept] for row in t[tag]] for tag in ("p","q")]
            z=solve(p,q,4,[labels[j] for j in kept])["curve"]
            if len(z)<4:
                continue
            final=z[-1]
            trials.append(dict(omit=[labels[j] for j in cover],
                         F3=z[2]["fixed"],A3=z[2]["adaptive"],F4=final["fixed"],
                         A4=final["adaptive"],best_fixed=final["addresses"],
                         program=final["choose"]))
        if any(z["F4"]!=z["A4"] for z in trials):
            break
    return trials


def run():
    out=[]
    for t in real_bags():
        rows=t["p"]+t["q"]
        r=price(rows,True)
        r["N"]=t["N"]
        r["columns"]=t["labels"]
        r["addresses"]={x:[a[0] for b in c["bags"] for a in b["rows"]
                          if sum(1<<t["labels"].index(j) for j in a[2]+a[3])==x]
                        for c in json.loads(Path("experiments/X87/checks.json").read_text())["cubes"]
                        if c["N"]==t["N"] for x in [0]+r["nonzero"]}
        r["erase"]=erase(t)
        out.append(r)
    return out


if __name__=="__main__":
    if sys.argv[1:]==["-"]:
        print(json.dumps(price(json.load(sys.stdin)["rows"]),ensure_ascii=False))
    else:
        data=run()
        content=json.dumps(data,ensure_ascii=False,indent=2)+"\n"
        if "--write" in sys.argv:
            (ROOT/"design.json").write_text(content)
        else:
            assert content==(ROOT/"design.json").read_text()
        for e in data:
            print(e["N"],e["dimension"],e["F2"]["two"],e.get("R"),e["contract"])
            print([(r["omit"],r["F4"],r["A4"]) for r in e["erase"]])
