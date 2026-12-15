"""Sufficient scalar inequality on three measured totals, with no asymptotic constants."""
from collections import Counter
from pathlib import Path
import json
from motion import rows, match, primes
from escape import flood


def profile(n, edges):
    d = flood(n, edges)
    top = max(d)
    # After multiplication closure, each live class has one least address.
    head = [True]*n
    for a,b,x in rows(n):
        head[x] = False
    def total(j):
        return sum(k < 0 or k > j for k in d)
    data = []
    for j in range(0,top+1):
        u = total(j)
        a = sum(head[2*i+1] and (k<0 or k>j) for i,k in enumerate(d))
        v = total(j+1)
        data.append([a,u,v,(2*a-2*u+v+1)//2])
    return data


def break_profile(n):
    P = primes(n)
    mp = {}
    for p in P:
        if p*p > n and n%p:
            width = len(range(p,n,2*p))
            for x in range(p,n,2*p):
                mp[x] = (width,x//p)
    edges = match(n,"sum")
    d = flood(n, edges)
    def level(x):
        return d[(x-1)//2]
    def key(x):
        return (x%210, mp.get(x,(0,0)), x in P)
    def stats(pairs):
        return Counter(tuple(sorted((key(a),key(b)))) for a,b in pairs)
    # Swap the partners of two triple addresses from equal marked classes.
    src = {}
    dst = {}
    for p in sorted(P):
        if 5*p <= n or 3*p >= n or 3*p not in mp:
            continue
        if level(p) == -1:
            src[key(3*p)] = 3*p
        if level(p)==1 and level(n-p)==0 and level(n-3*p)==0:
            dst[key(3*p)] = 3*p
    for k in sorted(src.keys() & dst.keys()):
        a,b = src[k],dst[k]
        altered = [(x,y) for x,y in edges if not ({x,y} & {a,b})]
        altered += [(a,n-b),(b,n-a)]
        assert stats(altered)==stats(edges)
        assert sorted(x for e in altered for x in e)==sorted(x for e in edges for x in e)
        def gold(e):
            return sorted((x,y) for x,y in e if x in P and y in P)
        assert gold(edges)==gold(altered)
        old,new = profile(n,edges),profile(n,altered)
        if old[-1][1] != new[-1][1]:
            return dict(N=n, swapped=[a,b], old=old, new=new,
                        same_pairs=len(gold(edges)), key=k)


if __name__=="__main__":
    old = list(map(json.loads,Path("sample.jsonl").read_text().splitlines()))
    extra = json.loads(Path("checks.json").read_text())["transfer"]["sum"]
    stages = Counter()
    saved = {}
    first_misses = []
    for row in old+extra:
        n = row["N"]
        vals = profile(n,match(n,"sum"))
        assert all(v[-1] <= row["r"] for v in vals)
        j = next((i for i,v in enumerate(vals) if v[-1]>0), -1)
        if n<=1600:
            stages[j] += 1
            if j<0 and len(first_misses)<10:
                first_misses.append([n,row["g"],row["r"]])
        if n in (34,50,52,682,1078) or n>1600:
            saved[n] = vals
    flips = [r for r in (break_profile(q["N"]) for q in extra) if r]
    obj = dict(columns=["classes","addresses","addresses_next","euler_lower"],
               small_first=list(sorted(stages.items())), small_misses=first_misses,
               examples=saved, same_transition=flips)
    print(stages,first_misses,[(r["N"],r["swapped"],r["old"][-1],r["new"][-1]) for r in flips])
    print(saved[110332])
    Path("lower.json").write_text(json.dumps(obj,indent=1)+"\n")
