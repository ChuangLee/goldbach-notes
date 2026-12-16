"""Exact TV for two finite, equally weighted bags of reusable tools.
stdin: {"p":[row,...],"q":[row,...],"budget":4}, optional labels.
Rows can repeat. Each entry is one answer, not a truth label.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent


def solve(p, q, budget, labels=None, **_):
    assert p and q
    m = len(p[0])
    assert all(len(r) == m for r in p+q)
    labels = labels if labels is not None else list(range(m))
    assert len(labels) == m
    # Integer weights at common denominator. Cancel identical rows before DP.
    d = Counter()
    for rows, w in ((p, len(q)), (q, -len(p))):
        for row in rows:
            d[tuple(row)] += w
    data = [(x, w) for x, w in sorted(d.items()) if w]
    mask = (1 << len(data))-1
    tests = []
    for j in range(m):
        sets = {}
        for i, (x, _) in enumerate(data):
            sets[x[j]] = sets.get(x[j], 0) | (1 << i)
        tests.append(sorted(sets.items()))

    @lru_cache(None)
    def score(u):
        return abs(sum(w for i, (_, w) in enumerate(data) if u >> i & 1))

    @lru_cache(None)
    def tree(u, k):
        value, addr = score(u), None
        if k and u & (u-1):
            for j, test in enumerate(tests):
                parts = [u & b for _, b in test if u & b]
                if len(parts) < 2:
                    continue
                v = sum(tree(b, k-1)[0] for b in parts)
                if v > value:
                    value, addr = v, j
        return value, addr

    def program(u, k):
        v, j = tree(u, k)
        if j is None:
            z = sum(w for i, (_, w) in enumerate(data) if u >> i & 1)
            return "+" if z > 0 else "-" if z < 0 else "="
        return [labels[j], {str(a):program(b & u, k-1) for a,b in tests[j] if b & u}]

    def fixed(indices):
        fibers = [mask]
        for j in indices:
            fibers = [f & b for f in fibers for _, b in tests[j] if f & b]
        return sum(map(score, fibers))

    den = 2*len(p)*len(q)
    profile = []
    for k in range(1, min(m,budget)+1):
        val, idx = max((fixed(sub),sub) for sub in combinations(range(m),k))
        top = tree(mask,k)[0]
        assert top >= val
        profile.append(dict(k=k, fixed=str(F(val, den)), adaptive=str(F(top, den)),
            addresses=[labels[j] for j in idx], choose=program(mask,k)))
    return dict(plus=len(p), minus=len(q), labels=labels,
                first=next((v["k"] for v in profile if v["fixed"]!="0"),None),
                reset="0" if profile and profile[0]["fixed"]=="0" else None,
                curve=profile)


def real_bags():
    doc=json.loads(Path("experiments/X87/checks.json").read_text())
    for c in doc['cubes']:
        labels=set()
        pairs=[]
        for bag in c["bags"]:
            hits=[]
            for x,y,a,b in bag["rows"]:
                assert x+y==c["N"]
                row={z for k in range(2,c["R"]+1) for z in [k,-k]
                     if (x if z>0 else y)%k==0}
                assert row==set(a+b)
                labels.update(row)
                hits.append(row)
            pairs.append(hits)
        labels=sorted(labels)
        p,q=[[[int(j in row) for j in labels] for row in bag] for bag in pairs]
        yield dict(N=c["N"],budget=len(labels),labels=labels,p=p,q=q)


def binary(d, alphabet=2):
    """Flat, perfect d+1 construction, binary only. Equal weights for d odd or even."""
    assert alphabet==2
    r=d//2+1
    out=[[],[]]
    words=list(product((0,1),repeat=d))
    for x in words:
        for i in range(2*r):
            for secret in (0,1):
                out[secret].append(list(x)+[secret^(sum(a^b for j,(a,b) in
                        enumerate(zip(x,v)) if j!=i)%2) for v in words])
    return dict(p=out[0],q=out[1],budget=d+1,
                labels=['X'+str(i) for i in range(d)]+['Y'+''.join(map(str,v)) for v in words])


def check():
    real={}
    for t in real_bags():
        result=solve(**t)
        assert result["first"]==3
        assert result["curve"][2]["adaptive"]==result["curve"][2]["fixed"]
        real[t["N"]]=result
    toys={}
    for d in (2,3,4):
        t=binary(d)
        result=solve(**t)
        assert result['first']==d
        assert result['curve'][-1]['adaptive']=='1'
        assert result['curve'][-1]['fixed']=={2:'1/2',3:'3/8',4:'3/8'}[d]
        toys[d]=result
    return dict(real=real, synthetic=toys)


if __name__=="__main__":
    if sys.argv[1:] == ["-"]:
        print(json.dumps(solve(**json.load(sys.stdin)),ensure_ascii=False))
    elif sys.argv[1:] == ["--example"]:
        print(json.dumps(binary(3)))
    else:
        result=check()
        content=json.dumps(result,indent=2,ensure_ascii=False)+"\n"
        if "--write" in sys.argv:
            (ROOT/"tables.json").write_text(content)
        else:
            assert content==(ROOT/"tables.json").read_text()
        for key,block in result.items():
            for n,entry in block.items():
                print(key,n,[(v["fixed"],v["adaptive"]) for v in entry["curve"]])
