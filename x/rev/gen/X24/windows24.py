"""Replay M55 over exact proper factors. No optimizer or third-party dependency."""
import json
import math
import sys
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[3]/'experiments'
sys.path.insert(0,str(EXP/'M51'))
from windows import split

D, R, WHEEL = 31, 2660, 200560490130
SOURCE = EXP/'M55/graph.json'


def sites(n, row):
    """Output u, a, d and signed t = d*u-a*n on the old grid."""
    x,j=row
    assert n%6==2
    p=j*(n//3)+x
    if not j:
        return [(n-p,1,1,-x)]
    return [(u,a,3,3*u-a*n) for u,a in ((p,j),(n-p,3-j))]


def grid(n,u,a,d,t,q,D=D,R=R):
    """Search c and the integer k after eliminating N. All grids other than 1 and 3."""
    assert u%q==0 and 1<q<u and d*u-a*n==t
    if q>D*(abs(t)+a*R) and math.gcd(u,math.factorial(D))==1 and d in (1,3):
        return
    base=d*(u//q)
    for c in range(1,D):
        for k in range(-((a*D*R+c*t)//q),(a*D*R-c*t)//q+1):
            b,r=divmod(c*base+k,a)
            if r:
                continue
            for e in range(c+1,D+1):
                if e==3 or math.gcd(c,e)!=1 or abs(c*t+k*q)>a*e*R:
                    continue
                h,rem=divmod(b,e)
                if rem or h<=1 or h%2==0:
                    continue
                v=q*h
                if 1<v<n-1:
                    yield e,c,v,k


def triangle(S):
    """Every pair can share a prime, but no prime can cover all three."""
    neighbors={i:{j for j in S if i<j and S[i]&S[j]} for i in S}
    triples=[]
    for i,adj in neighbors.items():
        for j in sorted(adj):
            for k in sorted(adj&neighbors[j]):
                if not S[i]&S[j]&S[k]:
                    triples.append([i,j,k])
    return triples


def certificate(S):
    """Unit-cost cover. Dominance on columns, then branch if necessary.
    Only return a minimum if a packing with the very same cost is found.
    """
    if any(not s for s in S.values()):
        raise ValueError('uncovered row')
    columns=defaultdict(set)
    for i,labels in S.items():
        for q in sorted(labels):
            columns[q].add(i)

    @lru_cache(None)
    def cover(todo):
        if not todo:
            return ()
        # Ties between equal columns use the lowest prime.
        groups={}
        for q in sorted(columns):
            v=todo.intersection(columns[q])
            if v:groups.setdefault(v,q)
        cols={key:q for key,q in groups.items() if not any(key<w for w in groups)}
        by_row={i:sorted(q for v,q in cols.items() if i in v) for i in todo}
        forced=sorted({v[0] for v in by_row.values() if len(v)==1})
        if forced:
            return tuple(forced)+cover(todo.difference(*(columns[q] for q in forced)))
        i=min(todo,key=lambda i:(len(by_row[i]),i))
        return min(((q,)+cover(todo-columns[q]) for q in by_row[i]),key=lambda v:(len(v),v))

    touched={i:set.union(*(columns[q] for q in s)) for i,s in S.items()}
    todo=set(S)
    packing=[]
    while todo:
        i=min(todo,key=lambda j:(len(todo&touched[j]),j))
        packing.append(i)
        todo-=touched[i]
    solution=sorted(cover(frozenset(S)))
    if len(packing)!=len(solution):
        raise ValueError('packing is not sharp on this input')
    return dict(cost=len(solution),packing=sorted(packing),primes=solution)


def full_rows():
    for x in range(1,R+1,2):
        for a in range(3):
            if a or (x>=3 and all(x%f for f in range(2,math.isqrt(x)+1))):
                yield x,a


def current(old,new,rows,expected):
    factors=[]
    S={}
    for i,row in enumerate(rows):
        ends=sites(new,row)
        fs=[sorted(split(u)) for u,*_ in ends]
        factors.append(fs)
        S[i]={q for vals in fs if len(vals)>1 for q in vals}
    result=dict(old=str(old),new=str(new),factors=factors,triangles=triangle(S),
                labels=len(set.union(*S.values())),cover=certificate(S),banks={})
    for key,source in [('residual',rows),('all',list(full_rows()))]:
        # A supplied prime must divide some composite endpoint properly on both sides.
        U=[u for row in source for u,*_ in sites(old,row)]
        bank=math.prod(U)
        free={q for q in set.union(*S.values()) if bank%q==0 and
              any(u!=q and u%q==0 for u in U)}
        unpaid={i:s for i,s in S.items() if s.isdisjoint(free)}
        result['banks'][key]=dict(rows=sorted(unpaid),**certificate(unpaid))
    assert sorted(unpaid)==expected
    result['isolation']=[]
    for i in sorted(unpaid):
        details=[]
        ends=sites(new,rows[i])
        for (u,a,d,t),fs in zip(ends,factors[i]):
            if len(fs)==1:
                continue
            for q in sorted(set(fs)):
                B=D*(abs(t)+a*R)
                hits=sorted(grid(new,u,a,d,t,q))
                details.append([str(u),q,B,[[e,c,str(v),k] for e,c,v,k in hits]])
        result['isolation'].append(dict(row=i,by_size=all(q>b for u,q,b,h in details),
                   absent=all(not h for u,q,b,h in details),details=details))
    return result


def summarize(r):
    field=lambda name:sum(a[name] for a in r['isolation'])
    return dict(new=r['new'],labels=r['labels'],minimum=r['cover']['cost'],
                triangles=len(r['triangles']),
                banks={k:[len(b['rows']),b['cost']] for k,b in r['banks'].items()},
                excluded=field('by_size'),absent=field('absent'))


def run():
    data=json.loads(SOURCE.read_text())
    out=dict(D=D,R=R,source='experiments/M55/graph.json',moves=[])
    for a in data['arcs']:
        r=current(int(a['old']),int(a['new']),data['residual'],a['outside'])
        out['moves'].append(r)
        print(summarize(r))
    return out


if __name__=='__main__':
    data=run()
    path=HERE/'windows.json'
    if '--check' in sys.argv:
        if data!=json.loads(path.read_text()):
            raise ValueError('regenerated data differ')
    else:
        path.write_text(json.dumps(data,separators=(',',':'))+'\n')
