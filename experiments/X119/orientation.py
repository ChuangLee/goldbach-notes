"""X119. Exact rational oracle to build the one-replacement determinant or a simulator.

python3 -B experiments/X119/orientation.py [example.json]
Input JSON is one object or a list, keyed by name, pi (0-based coarse labels),
old and extra. old[d], extra[d] give NEW vectors of price d as lists of values
on Y, X, respectively, starting at d=1. Constants and pullbacks are automatic.
Optional key free lists additional zero-cost vectors on X.
The last old layer is completed automatically to the full space. When modelling
primitive probes the caller must supply all within-row products up to that cost.
Coefficients must be integers or rational strings. No sampling or float fitting.
"""
import json
import sys
from fractions import Fraction as Q
from itertools import permutations
from math import prod


def dot(a,b):
    return sum((x*y for x,y in zip(a,b)),Q())


def unit(n,i):
    return [Q(j==i) for j in range(n)]


def add_basis(pivots,v):
    w = list(v)
    for i,t in pivots.items():
        if w[i]:
            w=[a-w[i]*b for a,b in zip(w,t)]
    for i,z in enumerate(w):
        if z:
            pivots[i]=[a/z for a in w]
            return True
    return False


def inverse_and_det(F):
    n=len(F)
    a=[list(row)+unit(n,i) for i,row in enumerate(F)]
    det=Q(1)
    for i in range(n):
        j=next((j for j in range(i,n) if a[j][i]),None)
        if j is None:
            return None,Q()
        if i!=j:
            a[j],a[i]=a[i],a[j]
            det=-det
        d=a[i][i]
        det*=d
        a[i]=[t/d for t in a[i]]
        for j in range(n):
            if j!=i and a[j][i]:
                a[j]=[z-a[j][i]*v for z,v in zip(a[j],a[i])]
    return [v[n:] for v in a],det


def distance(H,m):
    """Maximise delta with delta <= Hc <= 2-delta, all rows, c free.
    Initial slack basis, Bland rule, exact primal AND dual certificates.
    """
    k=len(H)
    size=2*k+1
    rows=[]
    for j,sign in enumerate((-1,1)):
        for i in range(m):
            h=[sign*v[i] for v in H]
            rows.append(h+[-t for t in h]+[Q(1)]+unit(2*m,len(rows))+[Q(2*j)])
    cost=[Q(0)]*(size+2*m+1)
    cost[size-1]=Q(-1)
    basis=list(range(size,size+2*m))
    while True:
        a=next((i for i,t in enumerate(cost[:-1]) if t<0),None)
        if a is None:
            break
        _,_,r=min((v[-1]/v[a],basis[i],i) for i,v in enumerate(rows) if v[a]>0)
        basis[r]=a
        v=rows[r]
        v=rows[r]=[t/v[a] for t in v]
        for i,w in enumerate(rows):
            if i!=r and w[a]:
                rows[i]=[t-w[a]*u for t,u in zip(w,v)]
        cost=[t-cost[a]*u for t,u in zip(cost,v)]
    point=[Q(0)]*(size+2*m)
    for i,w in zip(basis,rows):
        point[i]=w[-1]
    c=[point[i]-point[i+k] for i in range(k)]
    e=1-cost[-1]
    t=[x-y for x,y in zip(cost[size:size+m],cost[size+m:-1])]
    assert 0<=e<=1 and sum(t)==e and sum(map(abs,t))<=1
    assert all(dot(t,h)==0 for h in H)
    assert max(abs(1-dot(c,[v[i] for v in H])) for i in range(m))==e
    return e,c,t


def solve(spec):
    pi=spec["pi"]
    n,m=max(pi)+1,len(pi)
    if n<2 or sorted(set(pi))!=list(range(n)):
        raise ValueError("pi must cover 0..n-1, n>=2")
    old,extra=spec["old"],spec["extra"]
    Fcols=[]
    pivots={}
    d=[]
    fine=[]
    def data(row,l):
        if len(row)!=l or any(type(t) not in (int,str) for t in row):
            raise ValueError("vectors need correct lengths and integer/rational values")
        return [Q(t) for t in row]
    for i,layer in enumerate([[[1]*n]]+old+[[[int(a==b) for b in range(n)] for a in range(n)]]):
        for row in layer:
            f=data(row,n)
            if add_basis(pivots,f):
                d.append(i)
                Fcols.append(f)
                fine.append((i,[f[y] for y in pi]))
    for i,layer in enumerate([spec.get("free",[])]+extra):
        for b in layer:
            fine.append((i,data(b,m)))
    F=list(map(list,zip(*Fcols)))
    dual,det=inverse_and_det(F)
    H=[]
    prices=[]
    used={}
    for j,l in enumerate(dual):
        for i,b in fine:
            if i>=d[j]:
                continue
            v=[l[y]*t for y,t in zip(pi,b)]
            if add_basis(used,v):
                H.append(v)
                prices.append((j,i,b))
    e,c,t=distance(H,m)
    terms=[]
    row=[[Q()]*n for _ in pi]
    for (j,i,b),a in zip(prices,c):
        if not a:
            continue
        assert i+sum(d)-d[j]<sum(d)
        terms.append(dict(column=j,price=i,coeff=a,vector=b))
        for x,v in enumerate(b):
            row[x][j]+=a*v
    S=[dot(row[x],[l[y] for l in dual]) for x,y in enumerate(pi)]
    assert max(abs(1-z) for z in S)==e
    P=None
    if e:
        P=[n*z/e for z in t]
        assert sum(map(abs,P))==n/e and (min(P)>=0)==(e==1)
        for y in range(n):
            assert sum(v for a,v in zip(pi,P) if a==y)==1
        for i,b in fine:
            Jb=[sum(v*z for a,v,z in zip(pi,P,b) if a==y) for y in range(n)]
            assert all(dot(l,Jb)==0 for j,l in enumerate(dual) if i<d[j])
    # Direct determinant audit for small instances, cofactor identity suffices otherwise.
    checked=0
    if n<=5 and m<=30:
        for x,y in enumerate(pi):
            for ys in permutations(a for a in range(n) if a!=y):
                rest=[F[a] for a in ys]
                gold=inverse_and_det([F[y]]+rest)[1]/det
                guess=inverse_and_det([row[x]]+rest)[1]/det
                assert abs(gold)==1 and guess==gold*S[x]
                checked+=1
    return dict(name=spec["name"],T=sum(d),budget=sum(d)-1,dimension_H=len(H),
                distance=e,mean_variation=1/e if e else "infinite",
                case="common" if e==1 else "signed" if e else "exact",
                simulator=P,degree=d,F=F,det=det,replace=terms,S=S,
                determinants_checked=checked)


def demos():
    for name,pairs in [
        ("common",[(0,0),(1,1),(2,1),(3,0),(3,1),(3,2)]),
        ("signed",[(0,0),(1,1),(2,1),(3,0),(3,1)]),
        ("exact",[(0,0),(1,1),(2,1),(3,0)]),
    ]:
        yield dict(name=name,pi=[y for y,z in pairs],old=[[[0,1,0,1],[0,0,1,1]]],
                   extra=[[[z for y,z in pairs]]])
    # Unequal prices, non-multiplicative input, gaps in the old filtration.
    yield dict(name="delayed",pi=[0,1,2,3,4,4],old=[[],[[0,1,2,3,4]],[],[[0,1,4,9,16]]],
               extra=[[],[[0,1,2,3,7,8]]])
    # Menu on an old 2 x 3 table. The right report is free to the fine space only
    # at unit price. MENU proves it gives no extra power to the original reader.
    keys=[(s,i,j) for s in (-1,1) for i in range(3) for j in range(3) if i!=j]
    labels=sorted(set((s,i) for s,i,j in keys))
    old=[[s for s,i in labels]]+[[int(i==a) for s,i in labels] for a in range(2)]
    for modes in ([],[0],[1],[0,1]):
        extra=[[int(j==a) for s,i,j in keys] for a in range(2)]
        extra+=[[s*(2*int(j==a)-1) for s,i,j in keys] for a in modes]
        yield dict(name="menu"+str(modes),pi=[labels.index((s,i)) for s,i,j in keys],
                   old=[old],extra=[extra])


if __name__=="__main__":
    if len(sys.argv)>1:
        with open(sys.argv[1]) as fp:
            inputs=json.load(fp)
        inputs=inputs if isinstance(inputs,list) else [inputs]
    else:
        inputs=list(demos())
    reports=[solve(spec) for spec in inputs]
    if len(sys.argv)==1:
        assert [z["distance"] for z in reports[:3]]==[1,Q(2,3),0]
        assert [z["case"] for z in reports[-4:]]==["common"]*3+["exact"]
    print(json.dumps(reports,default=str,sort_keys=True,indent=1))
