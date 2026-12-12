"""Replay the three small twin SDP positives with dyadic Gram cuts in HiGHS."""
import csv
import time
import numpy as np
from hierarchy import Library, Row
from run import OUT, FIELDS, record, truth_check
from solve import full_sdp, outer_lp


def main():
    with (OUT/"twins-sdp.csv").open("w") as out, (OUT/"twins-cut-duals.csv").open("w") as du:
        wr=csv.DictWriter(out,fieldnames=FIELDS)
        wr.writeheader()
        dw=csv.writer(du)
        dw.writerow(("N","group","row","multiplier","rhs","contribution"))
        for N in (82,86,88):
            lib=Library(N,12,"twins")
            err=truth_check(lib)
            for k in range(1,9):
                start=time.monotonic()
                f=full_sdp(lib,lib.pack(k),keep_dual=(k==8))
                record(wr,lib,k,f,time.monotonic()-start,err)
            vals,vecs=np.linalg.eigh(f.dual["Z_dual"])
            # Each integer vector below defines a valid square on arbitrary order-one moments.
            H=np.rint((2**20)*(np.sqrt(vals[vals>1e-8])[:,None]*vecs[:,vals>1e-8].T)).astype(np.int64)
            np.savez_compressed(OUT/f"twins-cuts-{N}.npz",H=H,n=lib.nodes)
            for j,h in enumerate(H):
                h=h.astype(float)/(2**20)
                mat=np.outer(h[1:],h[1:])
                a,b=np.triu_indices(len(h)-1)
                coeff=-mat[a,b]*np.where(a==b,1,2)
                quad={(i,j):v for i,j,v in zip(a,b,coeff) if v}
                lib.rows.append(Row(8,f"Gram.{j}",-2*h[0]*h[1:],quad,-np.inf,h[0]**2))
            p=lib.pack(8)
            terr=np.max(p.violation(p.values(lib.truth))/p.scales)
            assert terr<1e-12
            start=time.monotonic()
            f=outer_lp(lib,p,keep_dual=True)
            f.method="LP+Gram"
            record(wr,lib,8,f,time.monotonic()-start,terr)
            assert f.lower>1e-3
            dw.writerows((N,*r) for r in f.dual)
            out.flush()


if __name__=="__main__":
    main()
