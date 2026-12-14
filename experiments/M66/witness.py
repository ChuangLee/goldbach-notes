"""Which single count changes sign? Keep the left vector and right totals fixed."""
from scan import HERE,panels,vm,json
from freeze import BOUNDS
import sectors
import numpy as np


def run():
    block = json.loads((HERE/'boundary.json').read_text())['0?11']['rows']
    s = panels.Source(block[-1][0])
    collisions = []
    for n,u,_,v,_ in block:
        if (u>0)==(v>0):
            continue
        a,b = [sectors.flags(s.rows(n),BOUNDS,w) for w in ('real','right')]
        assert np.array_equal(a.key,b.key) and np.array_equal(a.left,b.left)
        free,marked = a.key==8,a.key==10
        m,k = int(free.sum()),int(marked.sum())
        left,total = int(a.left[free].sum()),int(a.right[free|marked].sum())
        threshold = left+total-m
        lo,hi = max(0,total-m),min(total,k)
        h = []
        for row in (a,b):
            assert int(row.right[free|marked].sum())==total
            x = int(row.right[marked].sum())
            assert lo<=x<=hi
            h.append(x)
        assert [threshold-x for x in h]==[u,v]
        collisions.append(dict(N=n,m00=m,m10=k,L00=left,R=total,cut=threshold,
                               R10=h,interval=[lo,hi],deficit=[u,v]))
    return collisions


if __name__=='__main__':
    print(vm.encode(run()))
