"""Reproduce the LP grid, SDP cross-checks, support controls, or large primal witnesses."""
import argparse
import csv
from pathlib import Path
import time

import numpy as np
from hierarchy import Library, arithmetic
from solve import grouped_witness, projected_witness, outer_lp, full_sdp

OUT = Path(__file__).resolve().parent
LIMITS = (2,6,12)
GRID = [*range(50,152,2),180,210,256,300,420,512,840,1024,2310,4096,8192]
CONTROL = (50,60,62,98,120,210,326,512,1024)
FIELDS = ("N","Q","target","support","k","method","status","value","ratio","dual_lower",
          "max_scaled_error","min_eigen","true_value","HL","truth_max_scaled_error",
          "ap_fraction","char_fraction","ck_abs_upper","ck_bound","ck_fallback","seconds")


def truth_check(lib):
    # The extra support masks are hypotheses on competitors. Audit the unmasked library.
    parent = {"even":"open","pp-even":"pp","reflected":"pp"}.get(lib.support)
    real = Library(lib.N,lib.Q,lib.kind,parent) if parent else lib
    p = real.pack(8)
    values = p.values(real.truth)
    err = np.max(p.violation(values)/p.scales)
    assert err < 2e-11 and np.all(real.truth >= 0) and np.all(real.truth <= 1)
    assert abs(p.cost[len(real.nodes):] @ (real.truth[p.pairs[:,0]]*real.truth[p.pairs[:,1]])
               - real.true_value) < 1e-8*max(1,real.true_value)
    return err


def record(w,lib,k,fit,elapsed,terr):
    w.writerow(dict(N=lib.N,Q=lib.Q,target=lib.kind,support=lib.support,k=k,method=fit.method,
                    status=fit.status,value=fit.value,ratio=fit.value/lib.hl,dual_lower=fit.lower,
                    max_scaled_error=fit.violation,min_eigen=fit.eigen,true_value=lib.true_value,
                    HL=lib.hl,truth_max_scaled_error=terr,seconds=round(elapsed,4),**lib.audit))


def witness_file(lib,k,f,tag):
    name = f"{tag}-{lib.kind}-{lib.support}-{lib.N}-Q{lib.Q}-C{k}"
    keys = dict(n=lib.nodes,cap=lib.u,x=f.x)
    if f.method != "rank1":
        keys.update(pairs=lib.pack(k).pairs,y=f.y)
    np.savez_compressed(OUT / (name+".npz"),**keys)


def lp_grid(controls=False):
    label = "controls" if controls else "grid"
    with (OUT/(label+".csv")).open("w") as out, (OUT/(label+"-duals.csv")).open("w") as dout:
        w = csv.DictWriter(out,fieldnames=FIELDS)
        w.writeheader()
        dw = csv.writer(dout)
        dw.writerow(("N","Q","target","support","k","group","row","multiplier","rhs","contribution"))
        for N in (CONTROL if controls else GRID):
            for q in LIMITS:
                runs = [(t,"pp") for t in ("gold","twins")]
                if controls:
                    runs = [(t,s) for t in ("gold","twins")
                            for s in ("open","even","reflected","pp-even")]
                for kind,support in runs:
                    lib = Library(N,q,kind,support)
                    terr = truth_check(lib)
                    for k in range(1,9):
                        p = lib.pack(k)
                        keep = N <= 1024
                        t = time.monotonic()
                        f = outer_lp(lib,p,keep_dual=keep)
                        record(w,lib,k,f,time.monotonic()-t,terr)
                        if f.dual:
                            dw.writerows((N,q,kind,support,k,*row) for row in f.dual)
                        if (not controls and (N,q,k,kind) in
                            {(50,12,8,"gold"),(60,12,5,"gold"),(60,12,4,"gold"),(512,12,8,"twins")}):
                            witness_file(lib,k,f,"LP")
            out.flush()
            dout.flush()
            print(label,N,flush=True)


def sdp_grid():
    # The full symmetric matrix includes all entries, including ones omitted by the sparse LP.
    cases = [(50,12,"gold","pp"),(54,12,"gold","pp"),(60,12,"gold","pp"),
             (72,12,"gold","pp"),(98,12,"gold","pp"),(60,12,"twins","pp"),
             (98,12,"twins","pp"),(98,2,"gold","even"),(98,6,"gold","reflected"),(62,12,"gold","reflected")]
    with (OUT/"sdp.csv").open("w") as out:
        w = csv.DictWriter(out,fieldnames=FIELDS)
        w.writeheader()
        for N,q,kind,support in cases:
            lib = Library(N,q,kind,support)
            terr = truth_check(lib)
            for k in range(1,9):
                t = time.monotonic()
                f = full_sdp(lib,lib.pack(k),keep_dual=(N==60 and kind=="gold" and k==5))
                record(w,lib,k,f,time.monotonic()-t,terr)
                if f.dual:
                    d=f.dual
                    np.savez_compressed(OUT/"SDP-dual-60-Q12-C5.npz",n=lib.nodes,x=f.x,
                                        Y=d["Y"],Z_dual=d["Z_dual"],
                                        **{f"bound_{j}":v for j,v in enumerate(d["cone_bounds"])})
                    with (OUT/"SDP-dual-60-Q12-C5.csv").open("w") as so:
                        sw=csv.writer(so)
                        sw.writerow(("row","side","multiplier"))
                        sw.writerows(d["arithmetic"])
            out.flush()
            print("SDP",N,q,kind,support,flush=True)


def large_grid():
    with (OUT/"large.csv").open("w") as out:
        w = csv.DictWriter(out,fieldnames=FIELDS)
        w.writeheader()
        for N in (512,4096,16384,65536,262144,1000000):
            for kind in ("gold","twins"):
                lib = Library(N,12,kind,"pp")
                terr = truth_check(lib)
                p = lib.pack(8)
                t = time.monotonic()
                f = projected_witness(lib,p,tries=16)
                if f.x is None:
                    f = grouped_witness(lib,p,tries=8)
                record(w,lib,8,f,time.monotonic()-t,terr)
                if f.x is not None:
                    witness_file(lib,8,f,"witness")
                out.flush()
                print("large",N,kind,f.status,flush=True)
                del p,lib


def controls_fixed():
    # Literal unsieved Selberg parity sequence, with the same open box as true Lambda.
    with (OUT/"fixed-parity.csv").open("w") as out:
        w=csv.writer(out)
        w.writerow(("N","Q","target","k","row","max_scaled_violation","pair_value"))
        for N in CONTROL:
            for q in LIMITS:
                for kind in ("gold","twins"):
                    lib=Library(N,q,kind,"open")
                    truth_check(lib)
                    parity=arithmetic(N-1)[3]
                    x=(1+parity[lib.nodes])/lib.u
                    p=lib.pack(8)
                    bad=p.violation(p.values(x))/p.scales
                    a,b=p.pairs.T
                    target=p.cost[len(x):]@(x[a]*x[b])
                    for k in range(1,9):
                        ids=[i for i,r in enumerate(p.rows) if r.stage<=k]
                        j=ids[np.argmax(bad[ids])]
                        w.writerow((N,q,kind,k,p.rows[j].name,bad[j],target))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("part",choices=("grid","controls","sdp","large","fixed"))
    args=parser.parse_args()
    {"grid":lp_grid,"controls":lambda:lp_grid(True),"sdp":sdp_grid,"large":large_grid,
     "fixed":controls_fixed}[args.part]()
