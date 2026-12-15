"""X51 graph checks. Standard Python 3.8+, no writes."""
from collections import Counter
from itertools import combinations
from math import ceil, comb, gcd, isqrt, log, sqrt
import json


def sieve(n):
    p = bytearray(b'\1')*(n+1)
    p[:2] = bytes(2)
    for i in range(2,isqrt(n)+1):
        if p[i]:
            p[i*i::i] = bytes((n-i*i)//i+1)
    return p


def degree_graph(v):
    g = {x:set() for x in v}
    h = Counter()
    for x,y in combinations(v,2):
        d = gcd(x,y)
        h[d] += 1
        if d>1:
            g[x].add(y)
            g[y].add(x)
    return g,h


def nohit_expected(g,m):
    size = len(g)
    if type(m)!=int or not 0<=m<=size:
        raise ValueError("sample outside vertex set")
    base = comb(size,m)
    return sum(comb(size-len(nb),m) for nb in g.values() if size-len(nb)>=m)/base


def chebyshev(g,D,k):
    # The polynomial scaled by (M-D)^k has integer coefficients.
    M = len(g)
    if type(k)!=int or k<0 or type(D)!=int or not 1<=D<M:
        raise ValueError("expected nonnegative degree and 1 <= D < M")
    def f(z):
        if not k:
            return 1
        a = M+D-2*z
        p,q = 1,a
        for i in range(2,k+1):
            p,q = q,2*a*q-(M-D)**2*p
        return q
    stars = [sum(comb(len(nb),j) for nb in g.values()) for j in range(k+1)]
    row = [f(i) for i in range(k+1)]
    num = 0
    for t in stars:
        num += t*row[0]
        row = [y-x for x,y in zip(row,row[1:])]
    assert num==sum(f(len(nb)) for nb in g.values())
    assert all(abs(f(i))<=(M-D)**k for i in range(D,M+1))
    return dict(D=D,k=k,total=num/f(0),max_tail=(M-D)**k/f(0),
                bits_per_largest_moment=max(stars).bit_length())


def controls(N,A,B,M,full):
    P = sieve(N)
    V = [N-p for p in range(N//4+1,N//3+1) if P[p]]
    assert set(A+B+M)<=set(V) and len(set(A+B+M))==9
    assert [n%210 for n in A]==[n%210 for n in B]
    common = sorted(set(V)-set(A+B)) if full else M
    assert all(Counter(gcd(x,y) for y in A)==Counter(gcd(x,y) for y in B) for x in common)
    for d in range(1,isqrt(N)+1):
        assert sum(n%d==0 for n in A)==sum(n%d==0 for n in B)
    summaries = []
    saved = []
    for T in (A,B):
        table = common+T
        graph,hist = degree_graph(table)
        saved.append(hist)
        iso = [x for x in table if not graph[x]]
        prime = [x for x in table if P[x]]
        remaining = set(table)
        for x in table:
            if x not in remaining:
                continue
            y = min(graph[x]&remaining,default=None)
            if y is not None:
                remaining.difference_update([x,y])
        assert set(prime)<=set(iso)<=remaining
        assert not any(graph[x]&remaining for x in remaining)
        assert len(remaining)-len(prime)<=sum(P[:isqrt(N)+1])
        rec = dict(vertices=T,p=[N-x for x in T],degrees=[len(graph[x]) for x in T],
                   prime_count=len(prime),isolated=len(iso),greedy_unmatched=len(remaining),
                   two_star=sum(comb(len(v),2) for v in graph.values()))
        if full:
            rec["expected_uncovered"] = {str(m):nohit_expected(graph,m)
                                          for m in [32,128,512,1024]}
            D = max(1,int(sqrt(N)/log(N)**2))
            k = ceil(sqrt(len(table)/D)*log(log(N)))
            rec["chebyshev"] = chebyshev(graph,D,k)
        summaries.append(rec)
    assert saved[0]==saved[1]
    assert summaries[0]["prime_count"]-summaries[1]["prime_count"]==2
    assert summaries[0]["two_star"]!=summaries[1]["two_star"]
    return dict(N=N,window_size=len(V),cases=summaries,
                common="all window rows except A and B" if full else M,
                common_size=len(common),cut=isqrt(N),edge_count=sum(saved[0].values())-saved[0][1],
                gcd_histogram=[[q,v] for q,v in sorted(saved[0].items())])


def abstract(m,B):
    h = 1
    for i in range(1,m+1):
        h = h*i//gcd(h,i)
    rows = []
    for i in range(m+1):
        size = (B+1)*h*h*(1 if i==0 else 2)*comb(2*m,m+i)
        if i>0:
            assert size%((B+1)*i*i)==0
        rows.append([i*i*B,size])
    def diff(j):
        return sum((-1)**i*a*comb(d,j) for i,(d,a) in enumerate(rows))
    assert all(diff(j)==0 for j in range(m)) and diff(m)!=0
    return dict(m=m,B=B,degree_and_size=rows,stars_equal_through=m-1,
                next_difference=diff(m),isolated_difference=rows[0][1])


def run():
    a = controls(262144,[196037,176213,177677],[175667,188813,193217],
                 [194291,186491,192653],False)
    b = controls(262322,[185803,174901,175633],[179713,193801,194743],
                 [196591,190963,193849],True)
    return dict(small=a,near_full=b,abstract=[abstract(3,12),abstract(9,50)])


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    print(json.dumps(run(),indent=2))
