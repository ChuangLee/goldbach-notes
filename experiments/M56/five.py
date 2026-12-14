"""Enumerate the complete minimum layer for a fixed orientation of I3."""
from collections import defaultdict
from hashlib import sha256
from itertools import combinations_with_replacement, permutations, product
import json
import ring


def match_vc(tables):
    """Vilasini & Colbeck, PR Research 2, 033096, Table I rows 5..16.

    Fixed checksum of the twelve published numerators. Flatten the 6 x 6 array
    in row-major order, no delimiters, then join rows 5..16 by LF without final LF.
    """
    def digits(r):
        square = ((r[3], r[0]), (r[2], r[1]))  # vertices X0,Y1,X1,Y0 in cycle order
        return ''.join(str(square[a][b][3*x+y if a!=b else 3*y+x])
                       for a,x,b,y in product(range(2),range(3),range(2),range(3)))
    numbers = [5,6,8,7,10,9,11,12,13,14,16,15]
    assert len(tables)==len(numbers)
    lines = [digits(t) for _,t in sorted(zip(numbers,tables))]
    assert sha256('\n'.join(lines).encode()).hexdigest() == \
        'f42ee74ca37c028a5cb4bcbc96d87db1dc4a3ed79be216fcb92a25fb5573daa2'
    return numbers


def edge_options(c):
    # At m=5 the bound forces zero mass on every coefficient -1.
    bins = defaultdict(list)
    for cells in combinations_with_replacement([z for z,w in enumerate(c) if w>=0],5):
        row = tuple(cells.count(z) for z in range(9))
        left = tuple(sum(row[3*j:3*j+3]) for j in range(3))
        right = tuple(sum(row[j::3]) for j in range(3))
        bins[left].append((right, ring.dot(row,c), row))
    return bins


def closed(c):
    L = [edge_options(e) for e in c]
    for a,items in L[0].items():
        for b,i,r in items:
            for d,j,s in L[1][b]:
                for f,k,t in L[2][d]:
                    for e,l,u in L[3][f]:
                        if a==e and i+j+k+l==13:
                            yield (r,s,t,u)


def relabel(edges, p, start=0, step=1):
    """Old vertex v -> start+step*v, old letter a -> p[v][a]."""
    out = [[0]*9 for _ in range(4)]
    for v,row in enumerate(edges):
        w = (v+1)%4
        for z,n in enumerate(row):
            a,b = p[v][z//3], p[w][z%3]
            if step==1:
                out[(start+v)%4][3*a+b] = n
            else:
                out[(start-w)%4][3*b+a] = n
    return tuple(map(tuple,out))


def orbit(c,edges):
    return {relabel(edges, p, v, s) for p in product(permutations(range(3)),repeat=4)
            for v,s in product(range(4),(-1,1)) if relabel(c,p,v,s)==c}


def classify():
    ring.integral_bound()
    coeff = ring.ternary(ring.IDENTITY)
    c = tuple(tuple(coeff[i:i+9]) for i in range(0,36,9))
    cuts = [ring.chsh(p,s) for p in ring.CODES for s in ring.SIGNS]
    kept = set()
    count = 0
    for edges in closed(c):
        count += 1
        table = ring.flat(edges)
        if all(ring.dot(f,table)<=0 for f in cuts):
            kept.add(edges)
    # Decide integer feasibility independently of the real inequalities.
    for edges in kept:
        assert len(ring.binary_certificates(edges))==81
    todo = kept.copy()
    classes = []
    while todo:
        subset = orbit(c,min(todo))
        assert subset <= todo
        classes.append(sorted(subset))
        todo -= subset
    assert len(classes)==1
    return dict(m=5,I3=13,closed=count,binary_ok=len(kept),orbit_sizes=list(map(len,classes)),
                VC_table_I=match_vc(classes[0]),classes=classes)


if __name__ == '__main__':
    print(json.dumps(classify(),separators=(',',':')))
