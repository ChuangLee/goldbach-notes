"""Four cyclic edge tables. The certificate and all fillings use Python integers."""
from itertools import permutations, product, combinations_with_replacement
from math import isqrt, prod
import json

# Vertices 0,1,2,3 in cyclic order are A1,B1,A2,B2 in CGLMP Eq.(5).
BASE = (0, 1, 0, 0)
ALPH = 'LRD'
CODES = tuple(product(range(3), repeat=4))
SIGNS = tuple(s for s in product((-1,1), repeat=4) if prod(s)==-1)
PERMS = tuple(p for p in product(permutations(range(3)),repeat=4) if p[0][0]==0)
IDENTITY = PERMS[0]
UVD = ((1,-1,0),(0,0,1),(0,1,-1))  # input order U,V,B
ROWS = ((1068491,1070171,1075211,1073531),
        (1068953,1070633,1075673,1073993),
        (1069151,1070831,1075871,1074191),
        (1069661,1071341,1076381,1074701),
        (1069967,1071647,1076687,1075007))


def prime(x):
    return x>=2 and all(x%j for j in range(2,isqrt(x)+1))


def raw_tables(n, rows):
    """For each word select U, V or B at a vertex. Endpoints of an edge are distinct."""
    def read(x,i):
        if i==0:
            return 1
        return int(not prime(x)) if i==1 else int(prime(n-x))
    return [[sum(read(row[e],i)*read(row[(e+1)%4],j) for row in rows)
             for i,j in product(range(3),repeat=2)] for e in range(4)]


def inverse(raw):
    return [[sum(r[i*3+j]*UVD[a][i]*UVD[b][j] for i,j in product(range(3),repeat=2))
             for a,b in product(range(3),repeat=2)] for r in raw]


def edge_counts(rows, size):
    out = [[0]*(size**2) for _ in range(4)]
    for row in rows:
        for i in range(4):
            out[i][row[i]*size+row[(i+1)%4]] += 1
    return out


def check_tables(edges):
    m = sum(edges[0])
    for i,r in enumerate(edges):
        assert min(r)>=0 and sum(r)==m
        for j in range(3):
            assert sum(r[3*j:3*j+3]) == sum(edges[i-1][j::3])
    return m


def path(edges, drop):
    """Order rows from the first surviving edge, match copies at each shared label."""
    order = [(drop+j)%4 for j in (1,2,3,4)]
    i,j = order[:2]
    rows = []
    for z,count in enumerate(edges[i]):
        for _ in range(count):
            row = [None]*4
            row[i],row[j] = divmod(z,3)
            rows.append(row)
    for i,j in zip(order[1:],order[2:]):
        bins = [[v for v in range(3) for _ in range(edges[i][3*u+v])] for u in range(3)]
        for row in rows:
            row[j] = bins[row[i]].pop()
    got = edge_counts(rows,3)
    assert [i for i in range(4) if got[i]!=edges[i]] in ([],[drop])
    return [''.join(ALPH[x] for x in row) for row in rows]


def binary_map(edges,p):
    Y = [[0]*4 for _ in range(4)]
    for i,r in enumerate(edges):
        for z,count in enumerate(r):
            u,v = divmod(z,3)
            Y[i][2*(u==p[i])+(v==p[(i+1)%4])] += count
    return Y


def flat(Y):
    return tuple(c for r in Y for c in r)


def binary_certificates(edges):
    m = check_tables(edges)
    targets = {p:flat(binary_map(edges,p)) for p in CODES}
    needed = set(targets.values())
    got = {}
    for rows in combinations_with_replacement(tuple(product(range(2),repeat=4)),m):
        key = flat(edge_counts(rows,2))
        if key in needed:
            got[key] = [''.join(map(str,row)) for row in rows]
            needed.remove(key)
            if not needed:
                break
    assert not needed
    return {''.join(map(str,p)):got[key] for p,key in targets.items()}


def ternary(p):
    def coeff(i,x,y):
        d = (p[i][x]-p[(i+1)%4][y]-BASE[i])%3
        return (1,0,-1)[d]
    return [coeff(i,x,y) for i in range(4) for x,y in product(range(3),repeat=2)]


def chsh(p,sign):
    pos = sign.count(1)
    return [sign[i]*int((x==p[i])!=(y==p[(i+1)%4])) - (pos-1)*(i==0)
            for i in range(4) for x,y in product(range(3),repeat=2)]


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def integral_bound():
    # 12 triangle inequalities on disagreements. Their sum is a coefficient identity.
    forms = []
    for j in range(3):
        for e,p in enumerate(((j,(j+1)%3,j,j),(j,j,j,j),(j,j,(j-1)%3,j),
                              (j,j,(j-1)%3,(j-1)%3))):
            forms.append(chsh(p,tuple(1 if i==e else -1 for i in range(4))))
    C = ternary(IDENTITY)
    assert [sum(col) for col in zip(*forms)] == [6*c-4+4*(c==-1) for c in C]
    # Check all deterministic no-pair words. For the modular congruence we use
    # coefficient = 1 - (x-y-base) mod 3 and matching one-vertex marginals.
    local = [flat(edge_counts([row],3)) for row in CODES]
    assert max(dot(C,w) for w in local)==2
    assert all(dot(f,w)<=0 for f in forms for w in local)
    assert all((c-1+x-y-BASE[i])%3==0 for i in range(4)
               for x,y in product(range(3),repeat=2) for c in [C[i*9+3*x+y]])
    return dict(local_max=2,excess_multiple=3,minimum_rows=(6*3+3)//4,
                binary_facets=len(CODES)*len(SIGNS),I3_relabellings=len(PERMS))


def certify(n,rows):
    sites = {x for row in rows for x in row}
    assert len(sites)==4*len(rows)
    assert all(n//4<=x<n//4+n//32 for x in sites)
    assert all(x%j and (n-x)%j for j in range(2,isqrt(n)+1) if j**5<=n for x in sites)
    raw = raw_tables(n, rows)
    edges = inverse(raw)
    m = check_tables(edges)
    small = binary_certificates(edges)
    scores = [dot(flat(edges),ternary(p)) for p in PERMS]
    score = max(scores)
    assert score>2*m
    best = PERMS[scores.index(score)]
    paths = [path(edges,j) for j in range(4)]
    # Open the actual endpoints only for the upper witness.
    hits = sorted([x,n-x] for x in sites if prime(x) and prime(n-x))
    assert len(hits)==1
    return dict(N=n,rows=rows,raw_UVB=raw,LRD=edges,drop_edge=paths,
                binary=small,permutation=best,score=score,limit=2*m,actual=hits)


if __name__=='__main__':
    print(json.dumps(dict(bound=integral_bound(),example=certify(1<<22,ROWS)),separators=(',',':')))
