"""A small exact tester for a row-wise feature on a symmetric table.
Usage: echo '{"features":[[0],[1],[-1]]}' | python3.11 -B experiments/X121/face.py -
Inputs are rationals given as integers or strings. Label zero blocks a hit.
The star 0i is available. This is a small witness generator, not an optimizer.
"""
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement
from pathlib import Path
import json,sys

HERE=Path(__file__).resolve().parent


def solve(A,b):
    """One solution of A x=b, with free coordinates zero, or None."""
    a=[[Q(x) for x in row]+[Q(y)] for row,y in zip(A,b)]
    m=len(a)
    n=len(a[0])-1
    piv=[]
    for j in range(n):
        h=len(piv)
        k=next((i for i in range(h,m) if a[i][j]),None)
        if k is None:
            continue
        a[k],a[h]=a[h],a[k]
        a[h]=[v/a[h][j] for v in a[h]]
        for i in range(m):
            if i!=h and a[i][j]:
                a[i]=[x-a[i][j]*v for x,v in zip(a[i],a[h])]
        piv.append(j)
    if any(row[-1] for row in a[len(piv):]):
        return None
    x=[Q(0)]*n
    for i,j in enumerate(piv):
        x[j]=a[i][-1]
    assert [dot(row,x) for row in A]==b
    return x


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def show(x):
    return [int(a) if a.denominator==1 else str(a) for a in x]


def columns(request):
    f=[list(map(Q,row)) for row in request["features"]]
    d=len(f)
    if d<2 or not f[0] or any(len(r)!=len(f[0]) for r in f):
        raise ValueError("at least two feature vectors of equal positive dimension")
    r=len(f[0])
    delta=[[x-y for x,y in zip(row,f[0])] for row in f]
    src=request.get("edges")
    if src is None:
        src=combinations_with_replacement(range(1,d),2)
    edges=sorted({tuple(sorted(edge)) for edge in src})
    if any(len(e)!=2 or any(type(i)!=int or not 1<=i<d for i in e) for e in edges):
        raise ValueError("list allowed pairs with indices between 1 and d-1")
    mat=[]
    for i,j in edges:
        col=[Q(0)]*((d-1)*r)
        for a,b in ((i,j),(j,i)):
            for t,v in enumerate(delta[b]):
                col[(a-1)*r+t]+=v/2
        mat.append(col)
    return mat,edges


def lift(values,edges,d):
    """Lift signed mass on good edges to two nonnegative tables with equal margins."""
    M=[[Q(0)]*d for _ in range(d)]
    for (i,j),x in zip(edges,values):
        M[i][j]+=x/2
        M[j][i]+=x/2
    for i in range(1,d):
        M[i][0]=M[0][i]=-sum(M[i])
    M[0][0]=-sum(M[0])
    assert all(sum(row)==0 for row in M)
    return [[show([max(Q(0),s*x) for x in row]) for row in M] for s in (-1,1)]


def certify(request):
    C,edges=columns(request)
    d=len(request["features"])
    if not C:
        return dict(result="count",edges=[],constant=0)
    exact=solve(C,[1]*len(C))
    if exact is not None:
        return dict(result="count",edges=edges,linear=show(exact))
    r=len(C[0])
    # A signed combination summing to one with zero image must now exist.
    eq=list(zip(*C))+[[1]*len(C)]
    target=[0]*r+[1]
    witness=solve(eq,target)
    assert witness is not None
    def hidden(w):
        return dict(result="hidden",edges=edges,weights=show(w),same=lift(w,edges,d))
    if min(witness)>=0:
        return hidden(witness)
    # Small instances: look for a separating functional or zero in a simplex.
    if len(C)>18:
        raise ValueError("mixed signs: demonstration supports at most 18 edges after the linear check")
    for h in range(1,min(r+1,len(C))+1):
        for S in combinations(range(len(C)),h):
            B=[C[i] for i in S]
            z=solve(list(zip(*B))+[[1]*h],target)
            if z is not None and min(z)>=0:
                t=[Q(0)]*len(C)
                for i,v in zip(S,z):
                    t[i]=v
                return hidden(t)
            a=solve([[dot(x,y) for x in B] for y in B],[1]*h)
            if a is not None:
                v=[dot(row,a) for row in zip(*B)]
                price=[dot(row,v) for row in C]
                if min(price)>0:
                    return dict(result="positive",edges=edges,linear=show(v),gain=show(price),
                                count_ambiguity=lift(witness,edges,d))
    raise ArithmeticError("failed to find one side of the alternative")


def weave(bent):
    # Left labels 1..6, right labels 7..12. Scaling keeps all 12 labels distinct.
    f=[[0,0]]
    for i in range(12):
        x,y=[(1,0),(0,1),(-1,-1)][i%3]
        if bent and i==11:
            x=-2
        f.append([(i+1)*x,(i+1)*y])
    edges=[[1+3*t+i,7+3*(t^int(i==j==2))+j] for t in range(2) for i in range(3) for j in range(3)]
    for i in range(1,13):
        adj=[u+v-i for u,v in edges if i in (u,v)]
        eq=list(zip(*(f[k] for k in adj)))+[[1]*len(adj)]
        assert min(solve(eq,[0,0,1]))>0
    return dict(features=f,edges=edges)


def verify(request,answer):
    r=answer["result"]
    C,E=columns(request)
    if "linear" in answer:
        w=list(map(Q,answer['linear']))
        price=[dot(row,w) for row in C]
        assert min(price)>0
        if r=="count":
            assert all(x==1 for x in price)
    if r in ("positive","hidden"):
        maps=answer["same" if r=="hidden" else "count_ambiguity"]
        A,B=[list(map(lambda row:list(map(Q,row)),M)) for M in maps]
        assert list(map(sum,A))==list(map(sum,B))
        assert all(min(row)>=0 for M in (A,B) for row in M)
        for m in (A,B):
            assert all(m[i][j]==m[j][i] for i in range(len(m)) for j in range(len(m)))
            assert all((i,j) in E or not m[i][j] for i in range(1,len(m)) for j in range(i,len(m)))
        for coord in zip(*request['features']):
            q=list(map(Q,coord))
            assert [dot(row,q) for row in A]==[dot(row,q) for row in B]
        gx,gy=[sum(sum(row[1:]) for row in t[1:]) for t in (A,B)]
        assert gy-gx==1 and (gx==0)==(r=="hidden")


def experiment():
    plan=json.loads((HERE/"face-plan.json").read_text())
    tests=plan["tests"]|dict(straight=weave(False),bent=weave(True))
    out={}
    for name,request in tests.items():
        answer=certify(request)
        verify(request,answer)
        assert answer["result"]==plan["predictions"][name]
        out[name]=dict(request=request,answer=answer)
    return out


if __name__=="__main__":
    if sys.argv[1:]:
        req=json.load(sys.stdin if sys.argv[1]=="-" else open(sys.argv[1]))
        result=certify(req)
        verify(req,result)
    else:
        result=experiment()
    print(json.dumps(result,ensure_ascii=False,separators=(",",":")))
