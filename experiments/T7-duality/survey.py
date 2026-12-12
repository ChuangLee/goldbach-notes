"""SDP endpoint checks for zero LP bounds, and sensitivity to the row library."""
import csv
from dataclasses import replace
import time
import numpy as np
from hierarchy import Library
from solve import grouped_witness, outer_lp, full_sdp, projected_witness
from run import OUT, FIELDS, truth_check, record


def endpoints():
    with (OUT/"grid.csv").open() as f:
        grid=list(csv.DictReader(f))
    with (OUT/"endpoints.csv").open("w") as out:
        wr=csv.DictWriter(out,fieldnames=FIELDS)
        wr.writeheader()
        for row in grid:
            if row["Q"]!="12" or row["k"]!="8" or float(row["ratio"])>1e-7:
                continue
            N=int(row["N"])
            lib=Library(N,12,row["target"])
            err=truth_check(lib)
            p=lib.pack(8)
            start=time.monotonic()
            f=projected_witness(lib,p,tries=3)
            if f.x is None:
                f=grouped_witness(lib,p,tries=6)
            if f.x is None and N>150:
                f=grouped_witness(lib,p,tries=26,seed=701,groups=100)
            if f.x is None and N<=150:
                f=full_sdp(lib,p)
            record(wr,lib,8,f,time.monotonic()-start,err)
            out.flush()


def sensitivity():
    with (OUT/"sensitivity.csv").open("w") as out:
        wr=csv.writer(out)
        wr.writerow(("N","Q","target","variant","value","ratio","dual_lower","truth_scaled_error"))
        for N in (54,60,72,90,120,210,300,420,840,2310):
            for variant in ("base5","wide5","one_block5","divisor_only","no_vaughan8"):
                lib=Library(N,12)
                if variant=="wide5":
                    rows=[]
                    for r in lib.rows:
                        if r.stage<=3:
                            if r.name.startswith("short."):
                                _,l,h=r.name.split(".")
                                center=int(h)-int(l)
                            elif np.isfinite(r.lo):
                                center=(r.hi+r.lo)/2
                            else:
                                center=0
                            r=replace(r,lo=center+2*(r.lo-center),hi=center+2*(r.hi-center))
                        rows.append(r)
                    lib.rows=rows
                if variant=="one_block5":
                    a,b=[r for r in lib.rows if r.stage==5]
                    quad=a.quad.copy()
                    for key,v in b.quad.items():
                        quad[key]=quad.get(key,0.)+v
                    lib.rows=[r for r in lib.rows if r.stage!=5]+[
                        replace(a,name="Vaughan.all",lin=a.lin+b.lin,quad=quad)]
                if variant in ("divisor_only","no_vaughan8"):
                    lib.rows=[r for r in lib.rows if r.stage!=5]
                k={"divisor_only":6,"no_vaughan8":8}.get(variant,5)
                p=lib.pack(k)
                err=np.max(p.violation(p.values(lib.truth))/p.scales)
                assert err<1e-10
                f=outer_lp(lib,p)
                wr.writerow((N,12,lib.kind,variant,f.value,f.value/lib.hl,f.lower,err))


if __name__=="__main__":
    sensitivity()
    endpoints()
