"""Compare the same contrast on X48's tables and on actual residue cells.
All comparisons below allow both orientations of each one-sided report.
Only the new integer experiment has access to the original addresses.
"""
import json
from collections import Counter,defaultdict
from pathlib import Path
from fractions import Fraction as Q
from integer import sieve

HERE=Path(__file__).resolve().parent
LABELS=["none","H","S","ladder","P"]
SIGNS=[[0,0,0],[0,1,0],[0,0,1],[0,1,2],[1,0,0]]


def report(M,z):
    def read(A):
        return [(sum(row),sum(u*v for u,v in zip(row,z))) for row in A]
    return read(M),read(zip(*M))


def changed(M,z,whole=False):
    """The exact minimum along the one invisible direction, first cell only."""
    (r,c)=report(M,z)
    if z==[0,0,0]:
        lower=max(0,r[0][0]+c[0][0]-sum(x for x,_ in r))
        # Exchange 00 with a good square cell (any i,j>0).
        B=[list(row) for row in M]
        for i in [1,2]:
            for j in [1,2]:
                h=min(B[0][0],B[i][j])
                B[0][0]-=h
                B[i][j]-=h
                B[i][0]+=h
                B[0][j]+=h
        if M==list(map(list,zip(*M))) and not whole:
            B=[[Q(a+b,2) for a,b in zip(u,v)] for u,v in zip(B,zip(*B))]
        assert B[0][0]==lower
    else:
        v=[z[2]-z[1],z[0]-z[2],z[1]-z[0]]
        # All chosen contrasts have |v0| in {0,1} and a primitive v.
        if not v[0]:
            return [list(row) for row in M]
        assert abs(v[0])==1
        t=min(Q(M[i][j],x*y) for i,x in enumerate(v) for j,y in enumerate(v) if x*y>0)
        if whole:
            t=int(t)
        B=[[M[i][j]-t*x*y for j,y in enumerate(v)] for i,x in enumerate(v)]
    assert min(map(min,B))>=0 and report(B,z)==(r,c)
    if not whole and M==list(map(list,zip(*M))):
        assert B==list(map(list,zip(*B)))
    return B


def lower(M):
    a,b,c=[row[:3] for row in M[:3]]
    base=[a,b,c]
    ans=[changed(base,z)[0][0] for z in SIGNS]
    assert ans[1]==max(0,a[0]-c[2])
    assert ans[2]==max(0,a[0]-b[1])
    assert ans[3]==max(0,a[0]-Q(b[1],4),a[0]-c[2],a[0]-a[2],a[0]-c[0])
    assert ans[4]==a[0]
    if a[1]==b[0] and a[2]==c[0] and b[2]==c[1]:
        # A scalar sufficient for G-HH/4. Only rowsums and the new contrast.
        r,_=report(base,[0,1,2])
        assert 4*a[0]-b[1]==4*r[0][0]-2*r[1][0]-2*r[0][1]+r[1][1]
    return [int(4*x) for x in ans]


def matrix():
    return [[0]*3 for _ in range(3)]


def addressed(n,lp):
    def key(x):
        p=lp[x]
        return 0 if p==x else 1 if p**3>n else 2 if p**8>n else 3
    labels={x:key(x) for x in range(n//3+1,(2*n-1)//3+1)}
    pairs=defaultdict(list)
    total=matrix()
    for x in labels:
        y=n-x
        i,j=labels[x],labels[y]
        if 3 in (i,j):
            continue
        total[i][j]+=1
        if x<y:
            pairs[x%210].append((x,y))
    fixed=int(labels[n//2]==0)
    details=[]
    for z in SIGNS:
        w=labels.copy()
        cost=fixed
        observed=fixed
        for items in pairs.values():
            old=matrix()
            for x,y in items:
                old[labels[x]][labels[y]]+=1
            opt=changed(old,z,True)
            remain=[row[:] for row in opt]
            # Preserve precisely the cells that can be kept at their actual positions.
            loose=[]
            for x,y in items:
                i,j=labels[x],labels[y]
                if remain[i][j]>0:
                    remain[i][j]-=1
                else:
                    loose.append((x,y))
            for i,row in enumerate(remain):
                for j,k in enumerate(row):
                    for _ in range(k):
                        x,y=loose.pop()
                        w[x],w[y]=i,j
            assert not loose
            check=matrix()
            for x,y in items:
                check[w[x]][w[y]]+=1
            assert check==opt and report(check,z)==report(old,z)
            assert Counter((w[x],x%210) for edge in items for x in edge)==Counter(
                (labels[x],x%210) for edge in items for x in edge)
            cost+=2*opt[0][0]
            observed+=2*old[0][0]
        assert observed==total[0][0]
        assert sum(w[x]==w[n-x]==0 for x in w)==cost
        diff=[x for x in w if w[x]!=labels[x]]
        details.append(dict(min=cost,changed=len(diff),
                   first=([min(diff),labels[min(diff)],w[min(diff)],lp[min(diff)]] if diff else None)))
    q=lower(total)
    assert all(4*v['min']>=u for v,u in zip(details,q))
    return dict(N=n,true=total[0][0],fixed_point=fixed,four_times_global=q,addresses=details)


def experiment():
    plan=json.loads((HERE/"x48-plan.json").read_text())
    assert [plan['features'][key] for key in LABELS]==SIGNS
    src=[json.loads((HERE.parents[1]/name).read_text()) for name in plan['source'][1:]]
    existing=src[0]["cases"]
    rows=dict(small=existing[:13],original=existing[13:63],fresh=existing[63:],transfer=src[1]["cases"])
    assert len({r["N"] for g in rows.values() for r in g})==87
    data={}
    summary={}
    for name,group in rows.items():
        data[name]=[]
        for r in group:
            result={k:lower(r[k]) for k in ['real','rot210','SS_table'] if k in r}
            rot=r["rot210"]
            twin=[[rot[i][j]+rot[j][i] for j in range(3)] for i in range(3)]
            result["sym_twice"]=lower(twin)
            assert all(a<=2*b for a,b in zip(result["sym_twice"],result["rot210"]))
            data[name].append(dict(N=r['N'],**result))
        summary[name]={k:[sum(r[k][j]>0 for r in data[name]) for j in range(5)]
                       for k in data[name][0] if k!='N'}
    lp=sieve(max(plan["strict_centers"]))
    return dict(order=LABELS,summary=summary,four_times=data,
                strict=[addressed(n,lp) for n in plan["strict_centers"]])


if __name__=="__main__":
    print(json.dumps(experiment(),separators=(",",":")))
