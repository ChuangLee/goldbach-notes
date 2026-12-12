"""Check the Littlewood factorization on every applicable orbit, and its zero coverage."""
import argparse
import csv
from functools import lru_cache
from math import comb, inf
from pathlib import Path
import numpy as np

from table import HERE, PRIME, Table, points
from summarize import reflection, reflection_centers


def check(n, raw_dir, writer):
    p = PRIME[n]
    m = n//p
    def load(order):
        return Table(order,raw_dir / f't26-full-{order}.raw' if raw_dir else None)
    t = load(n)
    smaller = load(m) if m in PRIME else None
    raw = None if raw_dir is None else np.memmap(raw_dir/f't26-full-{n}.raw',dtype='uint8',mode='r')

    @lru_cache(None)
    def subval(b,s):
        if smaller:
            return smaller.lookup(b,s)
        assert m in (2,3,5)
        return comb(len(b),2)

    total = hit = overlap = 0
    for k,masks in enumerate(t.masks):
        if k%p or k==0:
            continue
        subsets = [points(mask) for mask in masks]
        periodic = {i for i,mask in enumerate(masks)
                    if (((mask<<m)&((1<<n)-1)) | (mask>>(n-m))) == mask}
        groups = [tuple(tuple(x//p for x in s if x%p==j) for j in range(p)) for s in subsets]
        refs = [(sum(s),reflection_centers(n,s)) for s in subsets] if p==2 else []
        for i in sorted(periodic):
            b = tuple(x for x in subsets[i] if x<m)
            for j,parts in enumerate(groups):
                if any(len(part)!=len(b) for part in parts):
                    predicted = inf
                else:
                    predicted = k*(n-m)//2 + p*sum(subval(b,part) for part in parts)
                if raw is None:
                    actual = t.index(k,i,j)
                else:
                    hi,lo = max(i,j),min(i,j)
                    byte = int(raw[t.starts[k]+hi*(hi+1)//2+lo])
                    actual = inf if byte==255 else byte+t.bases[k]
                if predicted != actual:
                    raise ArithmeticError((n,k,subsets[i],subsets[j],predicted,actual))
                total += 1
                if actual == inf:
                    weight = t.sizes[k][i]*t.sizes[k][j]*(1 if j in periodic else 2)*(1 if 2*k==n else 2)
                    hit += weight
                    if refs and reflection(n,k,refs[i],refs[j]):
                        overlap += weight
    writer.writerow([n,total,hit,overlap])
    print(n,total,hit,overlap,flush=True)
    t.close()
    if smaller:
        smaller.close()


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--raw-dir',type=Path)
    ap.add_argument('--output',type=Path,default=HERE/'quotient-check.tsv')
    a = ap.parse_args()
    with a.output.open('x') as out:
        writer=csv.writer(out,delimiter='\t',lineterminator='\n')
        writer.writerow(['M','periodic_row_orbit_checks','quotient_zero_both_sides','also_reflection'])
        for n in PRIME:
            check(n,a.raw_dir,writer)
