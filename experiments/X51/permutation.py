"""Original integer witnesses for the sign of a permutation.

Find one different prime per cycle. All products represent squarefree
reflections of primes in the SAME window. Candidate MR screening is
followed by full trial division in the separate verifier.
"""
from itertools import combinations,permutations
from pathlib import Path
from math import prod, factorial
from functools import lru_cache
import sys,json

HERE=Path(__file__).resolve().parent
N0=7420738134810


@lru_cache(None)
def screen(n):
    if n<2:
        return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%p==0:
            return n==p
    odd=n-1
    s=0
    while not odd&1:
        odd//=2
        s+=1
    for b in (2,3,5,7,11,13,17):
        u=pow(b,odd,n)
        if u==1 or u==n-1:
            continue
        for _ in range(s-1):
            u=(u*u)%n
            if u==n-1:
                break
        else:
            return False
    return True


@lru_cache(None)
def patterns(m):
    out=set()
    for p in permutations(range(m)):
        cycles=[]
        seen=set()
        for i in range(m):
            if i in seen:
                continue
            j=i
            row=[]
            while j not in seen:
                seen.add(j)
                row.append(j)
                j=p[j]
            cycles.append(tuple(row))
        out.add(tuple(cycles))
    assert len(out)==factorial(m)
    return sorted(out)


def around(center,bound):
    for i in range(bound+1):
        for j in ([center+i,center-i] if i else [center]):
            if screen(j):
                yield j


def fit(N,m,used):
    parts=patterns(m)
    cycles=sorted(set(t for row in parts for t in row),key=lambda t:(len(t),t))
    def legal(n):
        return N<2*n and 3*n<2*N and screen(N-n)
    # Order the pair variables by how many disjoint ones are already fixed.
    pairs=[t for t in cycles if len(t)==2]
    order=[]
    while pairs:
        z=max(pairs,key=lambda v:sum(not set(v).intersection(t) for t in order))
        pairs.remove(z)
        order.append(z)
    order.extend(t for t in cycles if len(t)>2)
    position={j:i for i,j in enumerate(order)}
    locks=[[] for j in order]
    for part in parts:
        last=max(part,key=lambda v:position.get(v,-1))
        if last in position:
            locks[position[last]].append([v for v in part if v!=last])
    center=round((0.58*N)**(1/m))
    candidates=[q for q in around(center,center//6) if q not in used]
    for seed in combinations(candidates,m):
        n=prod(seed)
        if not 54*N<=100*n<=62*N or not legal(n):
            continue
        chosen={(i,):v for i,v in enumerate(seed)}
        attempts=[0]*m
        def choose(i):
            if i==len(order):
                return True
            t=order[i]
            base=prod(seed[v] for v in t)
            need=sorted(prod(chosen[v] for v in others) for others in locks[i])
            for q in around(base,min(base//12,2000000)):
                if q in used or q in chosen.values():
                    continue
                attempts[len(t)-1]+=1
                if not all(legal(q*x) for x in need):
                    continue
                chosen[t]=q
                if choose(i+1):
                    return True
                del chosen[t]
            return False
        if choose(0):
            used.update(chosen.values())
            return dict(m=m,slot=[[list(k),chosen[k]] for k in cycles],attempts=attempts)


def run():
    failures=[]
    for multiple in range(1,5):
        used=set()
        groups=[]
        for m in (5,4,4,4):
            result=fit(N0*multiple,m,used)
            if not result:
                failures.append([multiple,m,len(groups)])
                break
            groups.append(result)
            print(N0*multiple,m,result['attempts'],flush=True)
        else:
            return dict(N=N0*multiple,missing=failures,groups=groups)
    raise RuntimeError(failures)


if __name__=='__main__':
    r=run()
    out=HERE/'permutation.json'
    raw=json.dumps(r,indent=2,sort_keys=True)+'\n'
    if '--check' in sys.argv:
        assert out.read_text()==raw
    else:
        out.write_text(raw)
