"""Read a stationary finite Markov chain from two relative displacements."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
import json


def mat(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)]
            for row in a]


def shift(n):
    return [[F(i==j) for j in range(n)] for i in range(n)]


def resolvent(a, r):
    # (1-r)I+rA
    return [[r*v+(1-r)*(i==j) for j,v in enumerate(row)]
            for i,row in enumerate(a)]


def inv(a):
    rows = [x+y for x,y in zip(a,shift(len(a)))]
    for j in range(len(a)):
        i = next(i for i in range(j,len(a)) if rows[i][j])
        rows[i], rows[j] = rows[j], rows[i]
        rows[j] = [x/rows[j][j] for x in rows[j]]
        for k in range(len(a)):
            if k!=j:
                rows[k] = [x-rows[k][j]*y for x,y in zip(rows[k],rows[j])]
    return [row[len(a):] for row in rows]


def thin(K, r):
    # Equivalent transition after two independently selected readout times.
    return mat(K,inv(resolvent(K, -r/(1-r))))


def triple(x, p, a):
    out = Counter()
    for i,j,k in product(range(len(x)), repeat=3):
        q = p[i]*a[i][j]*a[j][k]
        if q:
            out[x[j]-x[i], x[k]-x[i]] += q
    return out


def reconstruct(t):
    # No number of states, sites, probabilities or clock parameter given here.
    D = max(d for d,e in t)
    if D == 0:
        return [0],[F(1)],[[F(1)]]
    x = sorted(e for d,e in t if d==D)
    n = len(x)
    w = {k:sum(v for (d,e),v in t.items() if d==k) for k in [D,-D]}
    b = [[None]*n for _ in x]
    b[-1] = [t[D,y]/w[D] for y in x]
    b[0] = [t[-D,y-D]/w[-D] for y in x]
    p0 = w[D]/b[0][-1]
    pD = w[-D]/b[-1][0]
    for i,u in enumerate(x):
        b[i][0] = t[u-D,-D]/(pD*b[-1][i])
        b[i][-1] = t[u,D]/(p0*b[0][i])
    p = [t[D-u,-u]/(b[i][-1]*b[-1][0]) for i,u in enumerate(x)]
    assert sum(p)==1 and p[0]==p0
    idx = {u:i for i,u in enumerate(x)}
    for g in sorted({abs(a-b) for a,b in product(x,x) if a!=b},reverse=True):
        for d in [g,-g]:
            for u in (x if d>0 else reversed(x)):
                v = u+d
                if v not in idx:
                    continue
                i,j = idx[u], idx[v]
                if b[i][j] is not None:
                    continue
                z = D if d>0 else 0
                total = t[u-z,v-z]
                for h,y in enumerate(x):
                    if y==z or (a:=u+y-z) not in idx or (c:=v+y-z) not in idx:
                        continue
                    assert abs(a-y) > g
                    total -= p[h]*b[h][idx[a]]*b[idx[a]][idx[c]]
                b[i][j] = total/(p[idx[z]]*b[idx[z]][i])
    for i in range(n):
        b[i][i] = F(1)-sum(b[i][j] for j in range(n) if i!=j)
    assert triple(x,p,b)==t
    return x,p,b


def read_weights(x, weights, r):
    z = [sum(w) for w in weights]
    assert z == list(map(sum,zip(*weights)))
    K = [[F(y,v) for y in w] for w,v in zip(weights,z)]
    p = [F(v,sum(z)) for v in z]
    b = thin(K,r)
    assert all(v>0 for row in b for v in row)
    t = triple(x,p,b)
    xx,pp,bb = reconstruct(t)
    KK = mat(bb,inv(resolvent(bb,r)))
    assert xx == sorted(i-x[0] for i in x) and pp==p and KK==K
    return dict(address=xx, mass=list(map(str,pp)), r=str(r), records=len(t),
                kernel=[list(map(str,row)) for row in KK],
                extremal_event=str(sum(q for (d,e),q in t.items() if d==xx[-1])))


def windows(m):
    # Equivalence of complete trajectory laws up to a common reflection.
    gaps = [1]*m+[2]+[1]*(m-1)+[3]+[1]*m
    x=[0]
    for d in gaps:
        x.append(x[-1]+d)
    n=len(x)
    # Transition to each neighbor with probability 1/4 and hold otherwise.
    paths = Counter({(i,()):1 for i in range(n)})
    for k in range(1,m+2):
        new = Counter()
        for (i,p),count in paths.items():
            for j in (max(0,i-1),i,i,min(n-1,i+1)):
                new[j,p+(x[j]-x[i],)] += count
        paths=new
        hist=Counter()
        for (i,p),count in paths.items():
            hist[p]+=count
        assert sum(hist.values())==n*4**k
        symmetric = all(hist[tuple(-x for x in p)]==v for p,v in hist.items())
        assert symmetric == (k<=m)
    cue=(2,)+(1,)*(m-1)+(3,)
    assert hist[cue]==1 and hist[tuple(-i for i in cue)]==0
    return dict(m=m, addresses=n, frames_required=m+2,
                cue=cue, cue_probability=str(F(1,n*4**(m+1))),
                geometric_tvd_cap=str(F(m+1,2**m)))


def main():
    report = []
    for r in [F(1,2),F(1,4)]:
        report.append(read_weights([0,2,4,6,8,10],[
            [0,1,0,0,0,0], [1,0,1,0,0,0], [0,1,0,1,0,0],
            [0,0,1,0,1,0], [0,0,0,1,0,1], [0,0,0,0,1,0]],r))
        report.append(read_weights([-6,-5,-3,-2,0],[
            [0,1,0,0,0],[0,0,1,0,0],[0,0,0,1,0],
            [0,0,0,0,1],[1,0,0,0,0]],r))
    # Every row equal. The observed transition then has rank one.
    w = [3,1,4,1,5,9]
    report.append(read_weights([1,4,6,9,10,12],[[x*y for x in w] for y in w],F(0)))
    # Stationary, strictly positive, not reversible, many identical differences.
    report.append(read_weights([0,1,2,3,4,5],
                               [[1+(j==(i+1)%6)+(i+1)*(j+1) for j in range(6)]
                                for i in range(6)],F(0)))
    print(json.dumps(dict(reconstructed=report,
                     paths=[windows(m) for m in [1,2,3,5,7]]),indent=2))


if __name__ == '__main__':
    main()
