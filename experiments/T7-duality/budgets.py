"""Simultaneous integer certificate for the small-x AP and character budgets."""
import csv
import numpy as np
from hierarchy import LOG_SCALE, arithmetic, ilog
from run import OUT


def main():
    X=10**6
    base=arithmetic(X)[1]
    n=np.arange(X+1,dtype=np.int64)
    nz=np.flatnonzero(base)
    logs=np.zeros(X+1,dtype=np.int64)
    logs[nz]=[ilog(int(p)) for p in base[nz]]
    root=np.sqrt(n).astype(np.int64)
    root+=root*root<n
    assert np.all(root[1:]**2>=n[1:]) and np.all((root[1:]-1)**2<n[1:])
    rows=[]
    for q in range(2,13):
        units=np.flatnonzero(np.gcd(np.arange(q),q)==1)
        phi=len(units)
        l1=np.zeros(X+1,dtype=np.int64)
        largest=l1.copy()
        for a in units:
            hits=(n%q==a)&(base!=0)
            counts=np.cumsum(hits)
            err=np.abs(phi*np.cumsum(logs*hits)-n*LOG_SCALE)+2*phi*counts
            l1+=err
            largest=np.maximum(largest,err)
        den=2*root*phi*LOG_SCALE
        for kind,num,bnd in (("AP",largest,den),("character_l1",l1,den*(2*q-1).bit_length())):
            assert np.all(num[49:]<=bnd[49:])
            j=49+np.argmax(num[49:]/bnd[49:])
            rows.append((q,kind,j,num[j],bnd[j],num[j]/bnd[j]))
    with (OUT/"ap-budgets.csv").open("w") as out:
        w=csv.writer(out)
        w.writerow(("q","test","worst_X","integer_upper_numerator","integer_budget","ratio"))
        w.writerows(rows)


if __name__=="__main__":
    main()
