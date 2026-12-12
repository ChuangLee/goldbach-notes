"""Audit the exact precision obtainable from both labelled proper-quotient profiles."""
import argparse
import csv
from contextlib import nullcontext
from itertools import combinations
from math import factorial, prod
from pathlib import Path
import numpy as np

from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED
from quotient import canonical_counts
from table import BLOCK, HERE, PRIME, Table, points, vand
from summarize import rows_of_bytes


def check(n,raw_dir,out,archive):
    tab = Table(n,raw_dir/f't26-full-{n}.raw' if raw_dir else None)
    q = n//tab.p
    totals = [0,0,0]
    for k,masks in enumerate(tab.masks):
        by_class = {}
        ids,first,ws = [],[],[]
        sums,derivatives = [],[]
        den = prod(factorial(j) for j in range(k))
        for i,mask in enumerate(masks):
            xs = points(mask)
            counts = [0]*q
            for x in xs:
                counts[x%q] += 1
            sig = canonical_counts(n,bytes(counts))
            sums.append(sum(xs)%tab.p!=0)
            dim = prod(y-x for x,y in combinations(xs,2))//den
            degree = sum(xs)-k*(k-1)//2
            assert not k or (degree*dim)%k==0
            derivatives.append(bool(k and (degree*dim//k)%tab.p))
            w = vand(xs,tab.p)-tab.bases[k]
            if sig not in by_class:
                by_class[sig] = len(first)
                first.append(i)
                ws.append(w)
            g = by_class[sig]
            assert ws[g]==w
            ids.append(g)
        sums,derivatives = np.asarray(sums),np.asarray(derivatives)
        ids = np.asarray(ids,dtype=np.int32)
        ws = np.asarray(ws,dtype=np.int16)
        num = len(first)
        small = np.empty((num,num),dtype=np.int16)
        # Preserve a single truncated result per ordered pair of quotient classes.
        for c,i in enumerate(first):
            pos = tab.starts[k]+i*(i+1)//2
            block,loc = divmod(pos,BLOCK)
            line = tab.read_block(block)[loc:loc+i+1]
            if len(line)<i+1:
                line += tab.read_block(block+1)[:i+1-len(line)]
            entries = np.frombuffer(line,dtype=np.uint8)[first[:c+1]]
            v = np.minimum(entries,q+np.minimum(ws[c],ws[:c+1]))
            small[c,:c+1] = small[:c+1,c] = v
        if archive is not None:
            keys = b''.join(by_class)
            assert small.max()<255
            packed = b''.join(small[j,:j+1].astype(np.uint8).tobytes() for j in range(num))
            for name,data in (('keys',keys),('values',packed)):
                archive.writestr(ZipInfo(f'{name}-{n}-{k}'),data,compress_type=ZIP_DEFLATED,compresslevel=4)
        sizes = np.asarray(tab.sizes[k],dtype=np.int64)
        recovered = strict = 0
        for i,vals in enumerate(rows_of_bytes(tab,k)):
            g = ids[i]
            js = ids[:i+1]
            limit = q+np.minimum(ws[g],ws[js])
            exact = vals<limit
            assert np.array_equal(np.minimum(vals,limit),small[g,js])
            first_order = np.where(ws[g]>=ws[js], sums[i]&derivatives[:i+1],
                                   derivatives[i]&sums[:i+1]) & (ws[g]!=0) & (ws[js]!=0)
            assert np.array_equal(vals==np.maximum(ws[g],ws[js])+1,first_order)
            weights=2*sizes[i]*sizes[:i+1]
            weights[-1] //= 2
            recovered += int(np.sum(weights,where=exact))
            if ws[g]:
                strict += int(np.sum(weights,where=exact & (ws[js]!=0)))
        classes = num*(num+1)//2
        out.writerow([n,k,num,classes,recovered,strict])
        factor = 1 if 2*k==n else 2
        totals[0] += classes
        totals[1] += factor*recovered
        totals[2] += factor*strict
    tab.close()
    print(n,*totals,flush=True)


if __name__ == '__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--raw-dir',type=Path)
    ap.add_argument('--output',type=Path,default=HERE/'truncation.tsv')
    ap.add_argument('--archive',type=Path,help='write the new quotient-only lookup ZIP')
    args=ap.parse_args()
    context = ZipFile(args.archive,'x') if args.archive else nullcontext(None)
    with args.output.open('x') as out, context as archive:
        writer=csv.writer(out,delimiter='\t',lineterminator='\n')
        writer.writerow(['M','k_lower_half','one_side_classes','class_pairs','finite_below_cutoff','strict_finite_below_cutoff'])
        for n in PRIME:
            check(n,args.raw_dir,writer,archive)
