"""Make a finite set of probes before knowing the phases. See DESIGN.md."""
from fractions import Fraction as F
from math import gcd, lcm
from itertools import product
from pathlib import Path
import json

from probe import PHASES, RADII, GRID, isqrt, panel, write, decide


def reduce_rows(rows, n):
    a = [list(map(F, row)) for row in rows]
    pivots = []
    for j in range(n):
        k = len(pivots)
        h = next((i for i in range(k,len(a)) if a[i][j]), None)
        if h is None:
            continue
        a[k], a[h] = a[h], a[k]
        a[k] = [x/a[k][j] for x in a[k]]
        for i,_ in enumerate(a):
            if i != k and a[i][j]:
                a[i] = [x-a[i][j]*y for x,y in zip(a[i],a[k])]
        pivots.append(j)
    return a, pivots


def relations(points):
    # Work over Q then make a primitive integer relation. Reducing the
    # exponent matrix mod 2 directly would be wrong at nonprimitive indices.
    n = len(points)
    a, pivots = reduce_rows([[1]*n, *zip(*points)], n)
    free = [i for i in range(n) if i not in pivots]
    if not free:
        return dict(rank=0, simultaneous=True)
    v = [F(0)]*n
    v[free[0]]=F(1)
    for i,j in enumerate(pivots):
        v[j] = -a[i][free[0]]
    den = lcm(*(x.denominator for x in v))
    rel = [int(x*den) for x in v]
    assert gcd(*rel)==1
    assert not sum(rel) and all(not sum(x*y for x,y in zip(rel,c)) for c in zip(*points))
    return dict(rank=len(free), simultaneous=all(x%2 for x in rel), primitive=rel)


def dist(a,b):
    return sum((x-y)**2 for x,y in zip(a,b))


def design(support, q):
    points = list(map(tuple,support))
    if (not points or len(set(points)) != len(points) or
        len(set(map(len,points)))!=1 or not points[0] or
        any(type(x) is not int for pt in points for x in pt) or F(q)<=1):
        raise ValueError("need distinct integral exponent rows and q > 1")
    q = F(q)
    zero = [0]*len(points[0])
    radii = [[q**(2*x) for x in p] for p in points]
    scale = [q**dist(p,zero) for p in points]
    rows = [[F(1) if i==j else -q**(-dist(p,s))
             for j,s in enumerate(points)] for i,p in enumerate(points)]
    if min(map(sum,rows)) <= 0:
        raise ValueError('choose wider geometric spacing for the row-sum test')
    return rows, scale, radii, relations(points)


def infer(support, q, caps):
    rows, scale, _, rel = design(support, q)
    caps = list(map(F,caps))
    n = len(rows)
    if len(caps)!=n or min(caps)<0:
        raise ValueError('one nonnegative bound per row')
    a, pivots = reduce_rows([row+[cap/w] for row,cap,w in zip(rows,caps,scale)], n)
    b = [r[-1] for r in a]
    assert len(pivots)==n and min(b)>=0
    assert all(sum(x*y for x,y in zip(row,b))==c/w for row,c,w in zip(rows,caps,scale))
    return dict(upper=[str(x/w) for x,w in zip(b,scale)], relation=rel,
                status=("zero" if not max(caps) else
                        "attained" if rel["simultaneous"] else "strict"))


def tests():
    shapes = dict(line=[[0],[1],[2]], linear=[[0,0],[1,0],[0,1]],
                  rectangle=[[0,0],[1,0],[0,1],[1,1]],
                  scaled=[[0,0],[2,0],[0,2],[2,2]],
                  triangle_interior=[[0,0],[3,0],[0,3],[1,1]],
                  other=[[0],[1],[3],[4]])
    out = {k:infer(p,10,[1]*len(p)) for k,p in shapes.items()}
    for k in shapes:
        assert (out[k]['status']=='attained') == (k not in ('line','other'))
    # For the rectangle the term signs (+,+,+,-) permit any single term
    # to oppose all the others. With even exponents one uses a fourth root.
    for tag in ['rectangle','scaled']:
        _, _, radii, _ = design(shapes[tag],10)
        c = list(map(F,out[tag]["upper"]))
        k = shapes[tag][1][0]
        for i,(r,s) in enumerate(radii):
            seen = False
            for a,b in product((-1,1),repeat=2):
                x,y = a*r**k,b*s**k
                seen |= abs(c[0]+c[1]*x+c[2]*y-c[3]*x*y)==1
            assert seen
    # Two columns of height ratio 4 can collude. At ratio 9, (1,1)
    # has more weight than all other terms combined on the scaled diagonal.
    for t in (2,3):
        assert ((t-1)**2<=2)==(F(1,t) >= F(t-1,t+1))
        assert ((t-1)**2>2)==(2*F(1,t)+F(1,t*t)<1)
    out['geometry'] = dict(narrow_ratio=4, hidden=[1,1,1,-1], wide_ratio=9,
                           diagonal_margin=str(1-2*F(1,3)-F(1,9)))
    return out


def trial(entry):
    # Same three coefficients as probe.py. Give the last two different variables.
    X,Y,H = entry['X'], entry['Y'], entry['H']
    d = [F(Y*a-X*b, X*H) for a,b in zip(entry['A'],entry['B'])]
    support=[[0,0],[1,0],[0,1]]
    q=10
    _,_,rr,_=design(support,q)
    base=RADII[0]
    out=dict(N=entry['N'],kind=entry['kind'],q=q,base=str(base))
    for centre in (0,1):
        c=[d[0]+centre*(d[1]+d[2]),d[1]*base,d[2]*base]
        obs, worst=[], []
        for r,s in rr:
            best=min((c[0]+c[1]*r*x+c[2]*s*u)**2+(c[1]*r*y+c[2]*s*v)**2
                     for (x,y),(u,v) in product(PHASES,repeat=2))
            sq=best*GRID**2
            first=isqrt(int(sq))
            obs.append(str(F(first+(first*first<sq),GRID)))
            mx = abs(c[0])+abs(c[1])*r+abs(c[2])*s
            worst.append(str(F(-((-mx*GRID)//1),GRID)))
        for name,caps in [(str(centre),obs), ('any'+str(centre),worst)]:
            res=infer(support,q,caps)
            bounds=list(map(F,res['upper']))
            assert all(abs(x)<=b for x,b in zip(c,bounds))
            upper=bounds[0]+(1-centre)*sum(bounds[1:])/base
            assert abs(sum(d))<=upper
            out[name]=dict(caps=caps,bounds=res['upper'],upper=str(upper),positive=upper<1)
    # Matched budgets. Give the univariate test the same three queries,
    # dynamic range and rounding. Any allowed phase can be adversarial.
    # The maximum on each circle of a real quadratic follows from a quadratic
    # in cos(theta), checked at the endpoints and any internal vertex.
    p0,p1,p2=sum(d),d[1]+2*d[2],d[2]
    uni=[]
    for r in (base,base*q,base*q*q):
        a,b,c=p0,p1*r,p2*r*r
        choices=[F(-1),F(1)]
        if a*c:
            vertex=-b*(a+c)/(4*a*c)
            if abs(vertex)<1:
                choices.append(vertex)
        mx=max((a-c)**2+b*b+2*b*(a+c)*x+4*a*c*x*x for x in choices)
        sc=mx*GRID**2
        k=isqrt(int(sc))
        uni.append([str(r),str(F(k+(k*k<sc),GRID))])
    out['uni']=decide(2,uni,1)
    # The goal only needs the sum. Permit the old observer to pool the
    # two nonconstant columns before choosing a measurement.
    collapse=[]
    for r in (base,base*q,base*q*q):
        top = abs(p0)+r*abs(d[1]+d[2])
        collapse.append([str(r),str(F(-((-top*GRID)//1),GRID))])
    out['pool_then_probe']=decide(1,collapse,1)
    # One observation with known phase i on each variable has real part p0.
    # A direction-free bound with only the pool totals uses the simplex
    # A_1,A_2>=0 and A_1+A_2<=X, tested at the three vertices.
    b1,b2=entry['B'][1:]
    coarse=F(Y+abs(b1-b2),H)
    one=F(out['any1']['caps'][0])+base*coarse
    out['pool']=dict(upper=str(one),positive=one<1)
    assert abs(p0)<=min(one,F(out['uni']['upper']),F(out['pool_then_probe']['upper']))
    return out


if __name__=="__main__":
    write("geometry", tests())
    panels=json.loads((Path(__file__).parent/"integers.json").read_text())
    panels['fresh'] = [panel(n) for n in (4194302, 9699690, 1999966, 3543122)]
    panels['swaps'] = [panel(n,"swap") for n in (2**18, 4194302)]
    for moved,src in zip(panels['swaps'],[panels['trial'][0], panels['fresh'][0]]):
        assert all(src[k]==moved[k] for k in ('N','X','Y','H','B'))
    write('fresh', {k:panels[k] for k in ('fresh','swaps')})
    grouped={name:[trial(p) for p in g] for name,g in panels.items()}
    for label,entries in grouped.items():
        for e in entries:
            print(label,e["N"],*[round(float(F(e[c]['upper'])),4)
                                 for c in ('0','1','any0','any1','uni','pool','pool_then_probe')])
    write("sparse",grouped)
