"""Count labelled entries and check both character criteria against the numeric table."""
import argparse
import csv
from math import comb
from pathlib import Path
import numpy as np

from table import BLOCK, HERE, PRIME, Table, points, vand, vp


def reflection_centers(n, xs):
    pool = set(xs)
    return [(c, (len(xs)-sum(2*x%n == c for x in xs))//2 % 2)
            for c in range(n) if all((c-x)%n in pool for x in xs)]


def reflection(n, k, row, col):
    sr, centers_r = row
    sc, centers_s = col
    for a,sign_r in centers_r:
        for b,sign_s in centers_s:
            phase = (k*a*b-b*sr-a*sc)%n
            if (2*phase-(sign_r ^ sign_s)*n)%(2*n):
                return True
    return False


def periodic_balance(n, p, k, xs):
    pool = set(xs)
    period = balance = 1
    t = p
    while t <= n:
        if all((x+n//t)%n in pool for x in xs):
            period = t
        if all(sum(x%t==j for x in xs)*t==k for j in range(t)):
            balance = t
        t *= p
    return period,balance


def rows_of_bytes(t,k):
    pos = t.starts[k]
    for i in range(len(t.masks[k])):
        count = i+1
        block,loc = divmod(pos,BLOCK)
        data = t.read_block(block)[loc:loc+count]
        if len(data)<count:
            data += t.read_block(block+1)[:count-len(data)]
        yield np.frombuffer(data,dtype=np.uint8)
        pos += count


def summarize(n, raw, sizes_out, hist_out):
    t = Table(n,raw)
    summaries, histograms = [], []
    for k,masks in enumerate(t.masks):
        subsets = [points(mask) for mask in masks]
        sizes = np.array(t.sizes[k],dtype=np.int64)
        w = np.array([vand(xs,t.p)-t.bases[k] for xs in subsets],dtype=np.int16)
        per,bal = np.array([periodic_balance(n,t.p,k,xs) for xs in subsets],dtype=np.int16).T
        refl = [(sum(xs),reflection_centers(n,xs)) for xs in subsets] if n%2==0 else []
        h = np.zeros(256,dtype=np.int64)
        gaps = np.zeros(256,dtype=np.int64)
        littlewood = reflected = both = 0
        twice = 2*sizes
        for i,b in enumerate(rows_of_bytes(t,k)):
            end = i+1
            weights = twice[:end]*sizes[i]
            weights[-1] //= 2
            # Integer scatter-add, including for counts above the binary32 range.
            np.add.at(h,b,weights)
            z = b==255
            g = np.where(z,255,b-np.maximum(w[:end],w[i]))
            if np.any(g<0) or not np.array_equal(g==0,(w[:end]==0)|(w[i]==0)):
                raise ArithmeticError(('Vandermonde equality',n,k,i))
            np.add.at(gaps,g,weights)
            L = (per[i]>bal[:end]) | (per[:end]>bal[i])
            if np.any(L & ~z):
                raise ArithmeticError(('Littlewood',n,k,i))
            littlewood += int(np.sum(weights,where=L))
            if refl:
                E = np.array([reflection(n,k,refl[i],x) for x in refl[:end]])
                if np.any(E & ~z):
                    raise ArithmeticError(('reflection',n,k,i))
                reflected += int(np.sum(weights,where=E))
                both += int(np.sum(weights,where=E&L))
        count = comb(n,k)**2
        assert int(h.sum()) == int(gaps.sum()) == count
        for rank in sorted({k,n-k}):
            shift = (rank-k)*vp(n,t.p)*(n-n//t.p)//2
            summaries.append((n,rank,count,int(gaps[0]),count-int(gaps[0]+gaps[255]),
                              int(h[255]),littlewood,reflected,both))
            for measure,distribution,offset in [('omega',h,t.bases[k]+shift),('gap',gaps,0)]:
                histograms.extend((n,rank,measure,'inf' if j==255 else j+offset,int(distribution[j]))
                                  for j in np.flatnonzero(distribution))
    assert sum(r[2] for r in summaries)==comb(2*n,n)
    sizes_out.writerows(sorted(summaries))
    hist_out.writerows(sorted(histograms,key=lambda r:(r[0],r[1],r[2],10000 if r[3]=='inf' else int(r[3]))))
    totals = [sum(r[i] for r in summaries) for i in range(2,9)]
    print(n,*totals,flush=True)
    t.close()


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--raw-dir',type=Path)
    ap.add_argument('--out-dir',type=Path,default=HERE)
    a = ap.parse_args()
    with (a.out_dir/'by-size.tsv').open('x') as out1, (a.out_dir/'histogram.tsv').open('x') as out2:
        writers = [csv.writer(f,delimiter='\t',lineterminator='\n') for f in (out1,out2)]
        writers[0].writerow(['M','k','labelled','equality','finite_strict','zero','littlewood','reflection','both'])
        writers[1].writerow(['M','k','quantity','value','labelled'])
        for n in PRIME:
            summarize(n,a.raw_dir / f't26-full-{n}.raw' if a.raw_dir else None,*writers)
