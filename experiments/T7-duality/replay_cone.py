"""Reprice an approximate SDP dual on the whole unit box using a dyadic Gram factor."""
import argparse
import csv
import time
import numpy as np
from hierarchy import Library
from run import OUT, FIELDS, record, truth_check
from solve import full_sdp


def repair(lib,p,dual):
    n=len(lib.nodes)
    a,b=p.pairs.T
    vals,vecs=np.linalg.eigh(dual["Z_dual"])
    keep=vals>0
    H=np.rint((2**24)*np.sqrt(vals[keep])[:,None]*vecs[:,keep].T).astype(np.int64)
    assert int(np.max(abs(H)))**2*len(H)<2**62
    gram=(H.T@H).astype(float)/(2.**48)
    first=-2*gram[0,1:].copy()
    quad=-gram[1:,1:].copy()
    quad[a,b]+=p.cost[n:]/lib.hl
    c=-gram[0,0]
    byname={r.name:j for j,r in enumerate(p.rows)}
    prices=np.zeros(len(p.rows))
    for name,tag,z in dual["arithmetic"]:
        j=byname[name]
        z=round(z*2**36)/2**36
        if tag!="eq":
            z=max(0,z)
        if tag=="lo":
            z=-z
        prices[j]+=z/p.scales[j]
        rhs=p.lo[j] if tag=="lo" else p.hi[j]
        c-=z*rhs/p.scales[j]
    first+=p.A.T@prices
    quad[a,b]+=p.B.T@prices
    u,r,d=[np.maximum(0,np.rint(z*(2**36)))/(2**36) for z in dual["cone_bounds"][3:6]]
    first+=-u.sum(axis=1)+r.sum(axis=0)+r.sum(axis=1)+d
    quad+=u-r
    quad[np.diag_indices(n)]-=d
    c-=r.sum()+.25*d.sum()
    i,j=np.triu_indices(n,1)
    lower=(c+np.minimum(first,0).sum()+np.minimum(quad.diagonal(),0).sum()+
           np.minimum(quad[i,j]+quad[j,i],0).sum())*lib.hl
    return lower,H,prices,u,r,d


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("k",type=int,choices=(5,6,7,8))
    args=parser.parse_args()
    lib=Library(2310,12)
    terr=truth_check(lib)
    p=lib.pack(args.k)
    start=time.monotonic()
    f=full_sdp(lib,p,keep_dual=True,max_iters=1600 if args.k==8 else 450)
    if f.dual is not None:
        lower,H,prices,u,r,d=repair(lib,p,f.dual)
        np.savez_compressed(OUT/f"cone-2310-C{args.k}.npz",H=H,n=lib.nodes,prices=prices,
                            rows=[r.name for r in p.rows],upper=u,rlt=r,tangent=d)
    else:
        lower=0.
    with (OUT/f"sdp-2310-C{args.k}.csv").open("w") as out:
        wr=csv.DictWriter(out,fieldnames=FIELDS)
        wr.writeheader()
        record(wr,lib,args.k,f,time.monotonic()-start,terr)
        f.method="Gram-replay"
        f.status="dual_only"
        f.value=np.nan
        f.violation=np.nan
        f.eigen=np.nan
        f.lower=lower
        record(wr,lib,args.k,f,0.,terr)
    print(args.k,lower,flush=True)


if __name__=="__main__":
    main()
