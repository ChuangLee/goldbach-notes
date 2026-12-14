"""Check the two old and new coordinate systems on basis columns and archived data."""
from itertools import product
import json
import sys
from model import ROOT, dump

sys.path[:0] = [str(ROOT/'experiments/M54'),str(ROOT/'x/kg')]
import cube
import trade


def compare(words,d):
    # Make formal disjoint copies of the slots. Only the word table is compared.
    # The identity says nothing about reuse of the physical locations.
    n = 1<<d
    slots = [list(range(i*d,(i+1)*d)) for i in range(len(words))]
    V = {v for row,(x,y) in zip(slots,words) for j,v in enumerate(row) if not (x>>j)&1}
    B = {v for row,(x,y) in zip(slots,words) for j,v in enumerate(row) if (y>>j)&1}
    uvb = cube.observations(slots,V,B)
    old = cube.transform(uvb,cube.TO_CELLS)
    hist = [[0]*n for _ in range(n)]
    for x,y in words:
        for t,h in enumerate(hist):
            h[(x&~t)|(y&t)] += 1
    new = trade.invert(hist)
    cells = [0]*(3**d)
    for x,y,c in new['signed']:
        assert not x&y
        name = ''.join('L' if x>>j&1 else 'R' if y>>j&1 else 'D' for j in range(d))
        cells[cube.dot_index(name,'LRD')] = c
    assert old==cells and new['nonnegative']==(min(old)>=0)
    assert cube.transform(cells,cube.TO_READS)==uvb
    return sum(-v for v in old if v<0)


def run():
    basis = []
    for d in range(1,5):
        n = 1<<d
        for word in product(range(n),repeat=2):
            compare([word],d)
        # The M64 matching with no missing diagonals is the identity.
        diag = [(x,x) for x in range(n)]
        anti = [(x,(n-1)^x) for x in range(n)]
        for t in range(n):
            for arm in (diag,anti):
                assert sorted((x&~t)|(y&t) for x,y in arm)==list(range(n))
        assert [sum(not x&y for x,y in arm) for arm in (diag,anti)]==[1,n]
        basis.append(dict(d=d,columns=n*n,cells=3**d,zero_counts=[1,n]))
    tables = {}
    for tag in ('real','rolled'):
        rows = json.loads((ROOT/'x/kg/fibers'/('M64-'+tag+'.json')).read_text())['rows']
        assert all(v==[(v[0]&~t)|(v[15]&t) for t in range(16)] for _,_,v in rows)
        words = [(v[0],v[15]) for _,_,v in rows]
        tables[tag] = dict(starts=len(rows),negative_mass=compare(words,4))
    return dict(basis=basis,columns=sum(r['columns'] for r in basis),tables=tables)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    print(dump(run()))
