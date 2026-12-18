"""Finite marked cells.  All atom probabilities below are exact."""
from fractions import Fraction as F
from itertools import product, combinations, combinations_with_replacement
from collections import defaultdict
from math import prod, isqrt
from hashlib import sha256
import json

CELLS = ((25, 35), (49, 55), (65, 77), (85, 91), (95, 115))


def invert(cells, holes, p, cap):
    """Specify simultaneous nonempty states and invert on the actual cells."""
    edges = [set() for _ in cells]
    for i, j in combinations_with_replacement(range(len(cells)), 2):
        if any(a+b in holes for a in cells[i] for b in cells[j]):
            assert i != j
            edges[i].add(j)
            edges[j].add(i)
    choices = [[tuple(x for j, x in enumerate(c) if m >> j & 1)
                for m in range(1 << len(c))] for c in cells]

    def weight(row):
        J = {i for i,z in enumerate(row) if z}
        if any(x+y in holes for i,j in combinations(J, 2)
               for x in row[i] for y in row[j]):
            return F(0)
        factor = F(1)
        while J:
            v = J.pop()
            stack = [v]
            H = set()
            while stack:
                x = stack.pop()
                H.add(x)
                stack.extend(J & edges[x])
                J.difference_update(edges[x])
            if len(H)==1:
                factor *= p if len(cells[v])==1 else p/2
            elif len(H)>cap or any(len(row[j])>1 for j in H):
                return F(0)
            else:
                factor *= p**len(H)
        return factor

    table = {row:weight(row) for row in product(*choices)}
    for j in range(len(cells)):
        for row in table:
            if not row[j]:
                table[row] -= sum(table[row[:j]+(z,)+row[j+1:]]
                                  for z in choices[j][1:])
    assert sum(table.values()) == 1
    return table, edges


def bundle(cells, holes, p, cap):
    atoms, edges = invert(cells, holes, p, cap)
    assert min(atoms.values()) >= 0
    M = {tuple(sorted(sum(row,()))):w for row,w in atoms.items() if w}
    marks = list(sorted(sum(cells,())))
    lookup = {x:j for j,x in enumerate(marks)}
    def bits(S):
        return sum(1 << lookup[x] for x in S)
    moments = [F(0)]*(1 << len(marks))
    for J,w in M.items():
        moments[bits(J)] += w
        assert all(x+y not in holes for x,y in combinations_with_replacement(J,2))
    for j in range(len(marks)):
        for i in range(len(moments)):
            if not i >> j & 1:
                moments[i] += moments[i | (1 << j)]
    def query(S):
        return moments[bits(set(S))]
    cross = []
    for row in product(*[(None,)+c for c in cells]):
        J = tuple(x for x in row if x is not None)
        if len(J)>cap:
            continue
        expected = 0 if any(x+y in holes for x,y in combinations(J,2)) else p**len(J)
        assert query(J) == expected
        cross.append(expected)
    sums = defaultdict(F)
    for x,y in combinations_with_replacement(marks,2):
        sums[x+y] += query([x,y])*(1 if x==y else 2)
    assert all(query([x])==p for x in marks)
    assert all(sums[t]==0 for t in holes)
    digest = sha256(str(sorted((J,str(v)) for J,v in M.items())).encode()).hexdigest()
    stats = dict(cells=len(cells), holes=sorted(holes), p=str(p),
                 cell_edges=sum(map(len,edges))//2, positive_atoms=len(M),
                 smallest=str(min(M.values())), sha256=digest, tested=len(cross),
                 nonempty_groups=str(sum(sum(bool(set(c)&set(J)) for c in cells)*w
                                         for J,w in M.items())))
    return stats,sums,query


def main():
    out = []
    for base,new in [(CELLS, (120,140,150)),(((9,15),(21,25),(27,33),(35,39)),(36,48))]:
        a = sorted(sum(base,()))
        assert all(x%2 and any(x%d==0 for d in range(3,isqrt(x)+1)) for x in a)
        for cells in (base,tuple((x,) for x in a)):
            p=F(1,1000)
            ref,plain,old = bundle(cells,set(),p,len(cells))
            trials=[]
            for holes in ({new[0]},set(new)):
                changed,masked,now = bundle(cells,holes,p,len(cells))
                diff=[s for s in plain if plain[s]!=masked[s]]
                assert set(diff)==holes
                changed['changed_ordered']=[[s,str(plain[s]),str(masked[s])] for s in sorted(diff)]
                changed['lost_third']=next(([x,y,z,str(old([x,y,z])),str(now([x,y,z]))]
                   for x,y,z in combinations(a,3) if old([x,y,z]) != now([x,y,z])
                   and all(u+v not in holes for u,v in combinations([x,y,z],2))),None)
                changed['coarse_false_negative']=next(([x,y,str(now([x,y]))]
                    for i,j in combinations(range(len(cells)),2)
                    if any(u+v in holes for u in cells[i] for v in cells[j])
                    for x in cells[i] for y in cells[j] if x+y not in holes),None)
                trials.append(changed)
            failed,_=invert(cells,set(new),F(1,2),len(cells))
            assert min(failed.values()) < 0
            out.append(dict(groups=cells,baseline=ref,trials=trials,
                            smallest_atom_if_p_half=str(min(failed.values()))))
    print(json.dumps(out,indent=2))


if __name__ == '__main__':
    main()
