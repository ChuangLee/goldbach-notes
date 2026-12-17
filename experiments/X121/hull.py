"""Marginal tables plus one row-wise contrast. Certificates on reflected primes."""
from collections import Counter,defaultdict
from itertools import combinations
import json
from integer import sieve
from joint import HERE,case,digest

FIRST=[(0,1),(1,0),(0,1),(1,0),(0,2),(2,0),(0,2),(2,0)]
SECOND=[(0,0)]*4+[(1,1),(2,2),(1,2),(2,1)]


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def apply(matrix,vec):
    return [dot(row,vec) for row in matrix]


def outer(v):
    return [[x*y for y in v] for x in v]


def diag_count(M):
    return sum(sum(r[1:]) for r in M[1:])


def audit(plan):
    # Each two-color move has image (e_i-e_j) times a nonzero difference.
    z=plan["inside"]
    assert all(z[i]!=z[j] for i,j in combinations(range(len(z)),2))
    # Both tables below admit positive good edges. The count differs although
    # every row's contrast with (0,1,2) and every total remains fixed.
    v=[1,-2,1]
    a,b=([[max(0,s*x) for x in row] for row in outer(v)] for s in (-2,2))
    assert apply(a,plan["outside"])==apply(b,plan["outside"])
    assert list(map(sum,a))==list(map(sum,b))
    assert 0<diag_count(a)!=diag_count(b)>0
    assert all(table[i][i]%2==0 for table in (a,b) for i in range(3))
    return dict(positive_only=[a,b],totals=list(map(sum,a)),read=apply(a,plan["outside"]),
                counts=[diag_count(a),diag_count(b)])


def example(lp,n,plan):
    raw=case(lp,n,3,*plan["tau"],raw=True,spread=True)
    if not raw["complete"]:
        return dict(N=n,complete=False,stage="original",failure=raw["erase"]["losses"]+raw["add"]["losses"])
    grid=raw["bounds"]
    ps={x for x in range(2,grid[-1]) if lp[x]==x}
    pp={p for p in ps if n-p in ps}
    base=list(map(set,raw["erase"]["tables"]))
    extra=[t-ps for t in base]
    assert all(x//lp[x]<grid[1] for f in extra for x in f)
    assert all(n-x not in ps and n-x not in extra[0] for x in extra[0])
    block={p:i for i,(lo,hi) in enumerate(zip(grid,grid[1:])) if i for p in range(lo,hi) if p in ps}
    grouped=defaultdict(list)
    for p in sorted(pp):
        q=n-p
        if p<q:
            grouped[(block[p],block[q],p%plan['mod'],q%plan['mod'])].append((p,q))
    groups=[g[j:j+8] for g in grouped.values() for j in range(0,len(g)-7,8)]
    assert groups
    def omissions(template):
        missed=[set() for _ in range(3)]
        for g in groups:
            for (p,q),(i,j) in zip(g,template):
                missed[i].add(p)
                missed[j].add(q)
        missed[0].update(pp-set.union(*missed))
        return missed
    a,b=map(omissions,(FIRST,SECOND))
    def marks(h):
        return Counter((i,block[p],p%plan['mod']) for i,part in enumerate(h) for p in part)
    assert marks(a)==marks(b)
    exchange=[set() for _ in base]
    for i in [1,2]:
        need=Counter(block[p] for p in a[i])
        allowed=defaultdict(list)
        for p in sorted((ps-base[i])-pp):
            if p>=grid[1]:
                allowed[block[p]].append(p)
        for cell,size in need.items():
            if len(allowed[cell])<size:
                return dict(N=n,complete=False,stage="reassign",failure=[i,cell,size-len(allowed[cell])])
            exchange[i].update(allowed[cell][:size])
    exchange[0]=exchange[1]|exchange[2]
    def measure(h):
        tables=[(base[0]-exchange[0])|(pp-h[0])]+[(base[i]-h[i])|exchange[i] for i in [1,2]]
        assert all({p for p in pp if p not in t}==x for x,t in zip(h,tables))
        assert all(sum(p in t for t in tables)==2 for p in ps)
        assert all(t-ps==c and not any(p<grid[1] for p in t^r) for t,c,r in zip(tables,extra,base))
        assert all(sum(lo<=p<hi for p in t)==sum(lo<=p<hi for p in r)
                   for t,r in zip(tables,base) for lo,hi in zip(grid,grid[1:]))
        M=[[sum(n-x in v for x in t) for v in tables] for t in tables]
        mixed=[[sum(n-x in v for x in t) for v in [ps]+extra] for t in tables]
        K=[[sum(n-x in v for x in s) for v in h] for s in h]
        assert diag_count(K)==M[0][0]
        return M,mixed,K,digest(tables[0])
    x,one,kx,dx=measure(a)
    y,two,ky,dy=measure(b)
    assert one==two and list(map(sum,x))==list(map(sum,y))
    assert apply(x,plan["inside"])==apply(y,plan["inside"])
    assert apply(x,plan["outside"])!=apply(y,plan["outside"])
    assert apply(x,plan["exact"])!=apply(y,plan["exact"])
    assert x[0][0]==0 and y[0][0]==len(groups)*8
    v=[2,-1,-1]
    assert all(y[i][j]-x[i][j]==ky[i][j]-kx[i][j]==2*len(groups)*v[i]*v[j]
               for i in range(3) for j in range(3))
    return dict(N=n,complete=True,pp=len(pp),bundles=len(groups),first=groups[0],
                before=x,after=y,common_one_side=one,common_contrast=apply(x,plan['inside']),
                positive=[apply(t,plan["outside"]) for t in (x,y)],
                counts=[x[0][0],y[0][0]],color_edges=[kx,ky],table0_hashes=[dx,dy])


def experiment():
    plan=json.loads((HERE/"hull-plan.json").read_text())
    cases=plan["old"]+plan["fresh"]
    lp=sieve(max(cases))
    return dict(check=audit(plan),integers=[example(lp,n,plan) for n in cases])


if __name__=="__main__":
    print(json.dumps(experiment(),separators=(",",":")))
