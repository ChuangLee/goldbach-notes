"""Finite generators for every centered dilation on up to four binary reports.

Cancel antipodes, orient remaining sites by the high bit. The residual
integer vector on the (d-1)-cube has total and all first moments zero.
Every capacity-q report is automatic at a single surviving site per letter:
a word has some bit, and both values at that bit have total q.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations,product
from math import gcd

import logic


def determinant(m):
    if not m:
        return 1
    return sum(v*(-1)**i*determinant([r[:i]+r[i+1:] for r in m[1:]])
               for i,v in enumerate(m[0]) if v)


def kernel(d):
    if type(d) is not int or not 1<=d<=4:
        raise ValueError('centered primitive generator implementation needs 1..4 bits')
    n=1<<(d-1)
    weight=[bin(i).count('1') for i in range(n)]
    free=[i for i in range(n) if weight[i]>1]
    return [[(weight[j]-1 if not i else -int(bool(i&j)) if weight[i]==1 else int(i==j))
             for j in free] for i in range(n)]


def lift(rows,v):
    return tuple(sum(a*b for a,b in zip(r,v)) for r in rows)


def rays(rows):
    """All signed primitive lines cut out by r-1 independent coordinate walls."""
    r=len(rows[0])
    unique=set()
    if r:
        for walls in combinations(rows,r-1):
            z=[(-1)**i*determinant([a[:i]+a[i+1:] for a in walls]) for i in range(r)]
            g=gcd(*z)
            if g:
                unique.update(tuple(sign*a//g for a in z) for sign in (1,-1))
    return sorted(unique)


def sectors(d):
    rows=kernel(d)
    r=len(rows[0])
    v=rays(rows)
    images=[lift(rows,a) for a in v]
    compatible=[{j for j,b in enumerate(images) if j>i and all(p*q>=0 for p,q in zip(a,b))}
                for i,a in enumerate(images)]
    counts=Counter()
    interior=set()
    def extend(chosen,pool):
        for j in sorted(pool):
            indices=chosen+[j]
            size=len(indices)
            cols=[v[i] for i in indices]
            # Each coefficient denominator divides every nonzero full minor.
            den=gcd(*(abs(determinant([[u[t] for t in select] for u in cols]))
                      for select in combinations(range(r),size)))
            if not den:
                continue
            counts[size,den]+=1
            if den>1:
                for a in product(range(den),repeat=size):
                    if not any(a):
                        continue
                    z=tuple(sum(c*u[j] for c,u in zip(a,cols)) for j in range(r))
                    if all(x%den==0 for x in z):
                        interior.add(lift(rows,[x//den for x in z]))
            if size<r:
                extend(indices,pool&compatible[j])
    extend([],set(range(len(v))))
    return images,interior,counts


def wordlist(d,z):
    return tuple(sorted((i if x>0 else ((1<<d)-1)^i) for i,x in enumerate(z) for j in range(abs(x))))


def valid(d,words):
    q=len(words)//2
    return (q>0 and len(words)==2*q and all(0<=x<1<<d for x in words) and
            all(sum(x>>j&1 for x in words)==q for j in range(d)))


@lru_cache(4)
def catalogue(d):
    lines,interior,counts=sectors(d)
    # The preceding finite union contains every indecomposable. Therefore
    # domination inside the union is enough to delete all decomposables.
    candidates=set(lines)|interior
    keep=[]
    for v in sorted(candidates):
        if any(a!=v and all(p*q>=0 and abs(p)<=abs(q) for p,q in zip(a,v)) for a in candidates):
            continue
        keep.append(v)
    atoms=[(i,i^((1<<d)-1)) for i in range(1<<(d-1))]+[wordlist(d,v) for v in keep]
    assert len(set(atoms))==len(atoms) and all(valid(d,a) for a in atoms)
    by_degree={}
    for a in sorted(atoms,key=lambda x:(len(x),x)):
        by_degree.setdefault(len(a)//2,[]).append(a)
    return dict(d=d,free=len(kernel(d)[0]),oriented_rays=len(lines),
                sectors=[[n,g,w] for (n,g),w in sorted(counts.items())],
                residues=[list(v) for v in sorted(interior)],
                atoms=[[q,[list(a) for a in group]] for q,group in by_degree.items()])


def supports(data):
    """Least positive supports for the primitive-degree queries themselves.
    Composite sums can also answer a query. Include them before minimizing.
    """
    atoms={q:[frozenset(s) for s in group] for q,group in data['atoms']}
    table=[[frozenset()]]
    for q in range(1,max(atoms)+1):
        table.append(logic.minimal(a|b for k,g in atoms.items() if k<=q for a in g for b in table[q-k]))
    return [[q,[sorted(a) for a in table[q]]] for q in sorted(atoms)]


def solve(d):
    data=catalogue(d)
    return dict(data,supports=supports(data))
