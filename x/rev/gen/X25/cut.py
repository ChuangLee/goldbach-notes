"""Exact cut and local-marginal checks on the adjusted X22 mark table."""
from fractions import Fraction as Q
from functools import lru_cache
import importlib.util
import itertools
import json
from math import comb, gcd
from pathlib import Path

here=Path(__file__).parent
spec=importlib.util.spec_from_file_location('rectangle25',here/'rectangle.py')
rect=importlib.util.module_from_spec(spec)
spec.loader.exec_module(rect)


@lru_cache(maxsize=4096)
def sign(N,u):
    r=min(rect.inv.mirror.sieve.factor(u))
    return 1 if u*u<N*r**24 else -1


def local_word(t,positive,b=196):
    """Probability of one specified word, not of its positive count."""
    if b<2 or b%2 or not 0<=positive<=t<=b:
        raise ValueError('even population and feasible word size required')
    h=b//2-positive
    return Q(comb(b-t,h),comb(b,b//2)) if 0<=h<=b-t else Q(0)


def budget():
    bands=[Q(n,10000) for n in (4000,4500,4900,4990,4999)]
    rough=sum(6*(b-a)/(b*(Q(1,2)-a)) for a,b in zip(bands,bands[1:]))
    assert rough>38 and (38-24)**2-1-Q(1258,10**6)>194
    b=196
    corr=2*(local_word(2,2)-local_word(2,1))
    assert 194*corr < -Q(99,100)
    assert Q(99,100)/4==Q(2475,10000)
    return dict(uK_floor=str(rough),W_over_M_floor=97,population=b,
                correlation=str(corr),local_value_ceiling=str(194*corr),
                extra_vertex_eigenvalue=str(1+b*corr))


def compress(N,kept):
    """Dyadic band quotient of the symmetric adjacency matrix, including its diagonal."""
    def group(u):
        r=min(rect.inv.mirror.sieve.factor(u))
        return (u.bit_length()-1,r.bit_length()-1,sign(N,u))
    keys={u:group(u) for u in {x for u,v,_ in kept for x in (u,v)}}
    bands=sorted(set(keys.values()))
    index={t:i for i,t in enumerate(bands)}
    H=[[Q(0) for _ in bands] for _ in bands]
    for u,v,w in kept:
        i,j=index[keys[u]],index[keys[v]]
        H[i][j]+=w
        H[j][i]+=w
    return bands,H


def evaluate(N,edges,tau):
    """Finite subset. Give one unordered pair per edge and retain the supplied ratio."""
    if N<4 or N%2 or tau<=0:
        raise ValueError('positive fixed ratio and even sum required')
    tau=Q(tau)
    kept=[]
    deleted=[]
    seen=set()
    total=error=Q(0)
    for u,v in edges:
        edge=tuple(sorted((u,v)))
        if edge in seen:
            raise ValueError('duplicate edge')
        seen.add(edge)
        labels=rect.inv.recover(N,u,v)
        if not labels or gcd(N,u*labels[0])!=1 or not all(
                rect.inv.mirror.sieve.prime(p) for p in labels):
            raise ValueError('invalid reciprocal edge')
        w=Q(1)
        remove=False
        for t,p in zip((u,v),labels):
            mark=rect.local_mark(N,t,p)
            w*=1 if mark=='C' else -tau
            if (sign(N,t)>0)!=(mark=='C'):
                assert mark=='B'
                remove=True
        total+=2*w
        if remove:
            error+=2*w
            deleted.append(edge)
        else:
            assert w==sign(N,u)*sign(N,v)*abs(w)
            kept.append((u,v,abs(w)))
    W=sum((w for _,_,w in kept),Q(0))
    V=sorted(set(t for u,v,_ in kept for t in (u,v)))
    def cut(s):
        return sum((w for u,v,w in kept if s[u]!=s[v]),Q(0))
    fixed=cut({t:sign(N,t) for t in V})
    if total-error!=2*W-4*fixed:
        raise ArithmeticError('unordered versus ordered normalization')
    bands,H=compress(N,kept)
    value=sum((a[2]*b[2]*H[i][j] for i,a in enumerate(bands)
               for j,b in enumerate(bands)),Q(0))
    if value!=total-error or sum(map(sum,H))!=2*W:
        raise ArithmeticError('compressed diagonal or partition mismatch')
    best=None
    if len(V)<=12:
        best=max(cut(dict(zip(V,s))) for s in itertools.product((1,-1),repeat=len(V)))
    return dict(N=N,tau=str(tau),edges=len(seen),deleted=[list(e) for e in deleted],
                bands=[list(t) for t in bands],H=[list(map(str,row)) for row in H],
                W=str(W),cut=str(fixed),maxcut=None if best is None else str(best),
                reflection=str(total),removed=str(error),retained=str(total-error))


def report():
    t=rect.lift([13,19,37,43],8069393648031,2)
    a,b,c,d=t['vertices']
    mixed=rect.lift([13,19,37,43],261+210*13*19*37*43*195562,2)
    i,j,k,l=mixed['vertices']
    return dict(budget=budget(),examples=[
        evaluate(27206,[(245,879),(879,923),(923,245)],1),
        evaluate(t['N'],[(a,c),(a,d),(b,c),(b,d)],Q(3,2)),
        evaluate(mixed['N'],[(i,k),(i,l),(j,k),(j,l)],Q(3,2))])


if __name__=='__main__':
    print(json.dumps(report(),indent=2))
