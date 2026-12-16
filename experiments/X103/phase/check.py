"""Integer checks of trace.md and phase.md. Run python3 -B check.py."""
from fractions import Fraction
from itertools import combinations, product
from collections import Counter
import json


def trace_grid(m, n):
    # Diagonals of 2*M_ij. Coordinate 0 is shared by row and column 0.
    cells = [[Counter([i, (m-1)+j if j else 0]) for j in range(n)] for i in range(m)]
    for i in range(m):
        for j in range(n):
            assert sum(cells[i][j].values()) == 2
            assert cells[i][j] + cells[0][0] == cells[i][0] + cells[0][j]
    border = cells[0] + [row[0] for row in cells[1:]]
    assert len(border) == m+n-1
    # Lower triangular up to permuting the nonzero coordinates.
    assert border[0] == Counter({0: 2})
    assert sorted(next(k for k in cell if k) for cell in border[1:]) == list(range(1,m+n-1))
    ranks = Counter(len(cell) for row in cells for cell in row)
    assert ranks == {1: 1, 2: m*n-1}
    return dict(m=m, n=n, ranks=ranks, span=len(border), gamma=2*m*n-1)


def trace_bounds():
    # Check only the scalar inequalities separating cases, not continuous PSD feasibility.
    checked = 0
    for m,n in product(range(7,25), repeat=2):
        for p in range(2,7):
            for d in range(2,p+1):
                if 2*d < p:
                    continue
                for L in range(p-1):
                    b = L//d
                    assert b <= 1
                    drop = L if p <= 4 else L//2
                    assert m-b+n-drop-1 > 9
                    free = 4 if p <= 4 else 3
                    if n-free <= L:
                        assert (p,n,L)==(6,7,4)
                        assert 2*(m-3)>m-2 and m+n-2>9
                    checked += 1
    return checked


def phase(q):
    assert q >= 3 and q % 2 and all(q % i for i in range(2,q))
    n = q*q+1
    pts = list(product(range(q), repeat=2))
    # Direction d<q gives lines y-dx=t; direction q gives x=t.
    def line(a, d):
        x,y = a
        return x if d==q else (y-d*x)%q
    def label(d):
        return 1 if d < (q+1)//2 else -1
    def coeff(i,j):
        if i==j:
            return 0
        if n-1 in (i,j):
            return 1
        ds=[d for d in range(q+1) if line(pts[i],d)==line(pts[j],d)]
        assert len(ds)==1
        return label(ds[0])
    C=[[coeff(i,j) for j in range(n)] for i in range(n)]
    for i,j in product(range(n), repeat=2):
        assert sum(a*b for a,b in zip(C[i],C[j])) == (n-1)*(i==j)
    distributions=[]
    for s in (-1,1):
        tables=[]
        for d in range(q+1):
            if label(d)!=s:
                continue
            for plus in combinations(range(q),(q+1)//2):
                t=[1 if k in plus else -1 for k in range(q)]
                x=tuple(t[line(a,d)] for a in pts)+(s,)
                tables.extend((x,tuple(-v for v in x)))
        assert len(tables)==len(set(tables))
        assert all(sum(z)==0 for z in zip(*tables))
        for x in tables:
            assert all(sum(a*b for a,b in zip(row,x))==s*q*xi for row,xi in zip(C,x))
        for i,j in combinations(range(n),2):
            assert q*sum(x[i]*x[j] for x in tables) == s*C[i][j]*len(tables)
        distributions.append(tables)
    def tv(i,j):
        ct=[Counter((x[i],x[j]) for x in D) for D in distributions]
        return Fraction(sum(abs(ct[0][p]-ct[1][p]) for p in set(ct[0])|set(ct[1])),2*len(distributions[0]))
    assert {tv(i,j) for i,j in combinations(range(n),2)}=={Fraction(1,q)}
    # Swap one location with infinity in only one ensemble. Marginal fairness survives.
    x=distributions[0][0]
    swap=x[-1:]+x[1:-1]+x[:1]
    damaged=[i for i,(row,xi) in enumerate(zip(C,swap)) if sum(a*b for a,b in zip(row,swap)) != -q*xi]
    assert damaged
    return dict(q=q,n=n,support_each=len(distributions[0]),quantum_tv=1,
                fixed_two_tv=str(Fraction(1,q)),swap_eigenvector_failure=len(damaged))


if __name__ == "__main__":
    print(json.dumps(dict(trace=[trace_grid(m,n) for m,n in [(7,7),(7,9),(13,8),(20,21)]],
                          checked_scalar_cases=trace_bounds(),
                          phase=[phase(q) for q in (3,5,7)]), ensure_ascii=False, indent=2))
