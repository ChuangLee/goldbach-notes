"""Finite robustness check at Q=floor(sqrt(X)), using streamed APs for the larger witnesses."""
import csv
import math
import time
import numpy as np
from hierarchy import Library, arithmetic, characters, check_budgets, ap_widths
from run import FIELDS,OUT,truth_check,record
from solve import outer_lp


def max_ratio(weights,nodes,N,Q,widths):
    X=N-1
    worst=0.
    for q in range(2,Q+1):
        masses=np.bincount(nodes%q,weights=weights,minlength=q)
        units=np.gcd(np.arange(q),q)==1
        center=X/np.count_nonzero(units)
        ap,twist=widths[q]
        worst=max(worst,np.max(abs(masses[units]-center))/ap,
                  np.max(masses[~units])/X.bit_length())
        tab=characters(q)
        sums=tab@masses
        main=X*np.all(np.isclose(tab[:,units],1.),axis=1)
        worst=max(worst,np.max(abs(sums.real-main))/twist,np.max(abs(sums.imag))/twist)
    return worst


def main():
    with (OUT/"growing-q.csv").open("w") as out:
        wr=csv.DictWriter(out,fieldnames=FIELDS)
        wr.writeheader()
        for N in (50,60,98,210,512,1024,2310):
            Q=math.isqrt(N-1)
            for target in ("gold","twins"):
                lib=Library(N,Q,target)
                terr=truth_check(lib)
                for k in range(1,9):
                    p=lib.pack(k);start=time.monotonic();f=outer_lp(lib,p)
                    record(wr,lib,k,f,time.monotonic()-start,terr)
            out.flush()
    with (OUT/"growing-q-witness.csv").open("w") as out:
        wr=csv.writer(out)
        wr.writerow(("N","target","Q","true_C2_max_fraction","witness_C2_max_fraction","widened_moduli","C8_witness_pass"))
        for N in (4096,16384,65536,262144,1000000):
            # Cap at 127 to keep the exhaustive character tables small in the largest runs.
            Q=min(127,math.isqrt(N-1))
            for target in ("gold","twins"):
                f=np.load(OUT/f"witness-{target}-pp-{N}-Q12-C8.npz")
                widths={}
                check_budgets(N-1,Q,target,widths)
                widened=sum(widths[q]!=ap_widths(N-1,q,sum(math.gcd(q,a)==1 for a in range(q)))
                            for q in range(2,Q+1))
                true=arithmetic(N-1)[5][f["n"]]
                tr=max_ratio(true,f["n"],N,Q,widths)
                assert tr<=1+1e-12
                wratio=max_ratio(f["x"]*f["cap"],f["n"],N,Q,widths)
                wr.writerow((N,target,Q,tr,wratio,widened,int(wratio<=1+1e-12)))
            out.flush()


if __name__=="__main__":
    main()
