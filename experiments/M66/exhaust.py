"""Exhaust signed tables before grouping by margins. Compare to the layered solver."""
from collections import Counter
from itertools import product
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'x/kg'))
import layers
import procedure as vm


def enumerate_inputs(m):
    nr,nc = len(m),len(m[0])
    opt = {}
    rows = 0
    for flat in product(*(range(-v,v+1) for row in m for v in row)):
        r = tuple(sum(flat[i*nc:(i+1)*nc]) for i in range(nr))
        c = tuple(sum(flat[j::nc]) for j in range(nc))
        if min(r+c)<0:
            continue
        rows += 1
        v = sum(max(0,-z) for z in flat)
        opt[r,c] = min(opt.get((r,c),v),v)
    depths = Counter()
    for (r,c),best in opt.items():
        p = dict(mode='margins',m=m,row=list(r),col=list(c))
        result = layers.solve(p)
        v = layers.verify(p,result['certificate'])
        assert v['value']==best
        # Exhaust all binary thresholds independently of the network.
        q = max(sum(z for z,t in zip(r,s) if t)-sum(z for z,t in zip(c,u) if t)-
                sum(m[i][j] for i in range(nr) for j in range(nc) if s[i] and not u[j])
                for s in product((0,1),repeat=nr) for u in product((0,1),repeat=nc))
        assert v['binary']==q
        depths[v['depth']] += 1
    return dict(m=m,eligible=rows,reports=len(opt),depths=depths)


if __name__=='__main__':
    print(vm.encode([enumerate_inputs(m) for m in (
        [[1]*3]*3,[[2,0,1],[2,2,0],[0,2,2]],[[1,1,0,1],[0,1,1,0],[1,0,1,1]],
        [[2,0,0,0],[2,2,0,0],[0,2,2,0],[0,0,2,2]])]))
