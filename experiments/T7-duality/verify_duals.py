"""Interval replay of every positive primary HiGHS dual, including the three twin Gram cases."""
import csv
from collections import defaultdict
from functools import lru_cache
import math
import numpy as np
from hierarchy import Library,arithmetic,ap_widths
from run import OUT
from verify import box,Interval,S,checked_prefix,log_box,c5_coefficients


def add(row,key,value):
    row[key]=row.get(key,box(0))+value


def cap(i,base):
    return 2*log_box(base[i])


@lru_cache(maxsize=2048)
def arithmetic_row(N,qmax,target,name,side):
    X=N-1
    spf,base,mu,_,_,_=arithmetic(X)
    n=np.flatnonzero(base)
    row={}
    typ=name.split(".")[0]
    rhs=box(0)
    if typ in ("Vaughan","divisor"):
        upper=int(name.split(".")[1])
        cut=max(2,math.isqrt(math.isqrt(X))) if typ=="Vaughan" else 1
        for i in n:
            t=N-i if target=="gold" else i+2
            if int(i>X//2)!=upper or t>X:
                continue
            h,c=c5_coefficients(t,cut,spf,mu)
            add(row,i,cap(i,base)*h)
            for d,coef in c.items():
                if base[d] and coef:
                    add(row,(min(i,d),max(i,d)),-coef*cap(i,base)*cap(d,base))
    elif typ in ("factorial","Selberg"):
        second=typ=="Selberg"
        for i in n:
            row[i]=(X//i)*cap(i,base)*(log_box(i) if second else 1)
            if second:
                for j in n[:np.searchsorted(n,X//i,side="right")]:
                    add(row,(min(i,j),max(i,j)),(X//(i*j))*cap(i,base)*cap(j,base))
        rhs=sum((log_box(i)*(log_box(i) if second else 1) for i in range(1,N)),box(0))
    else:
        sgn=1 if side=="hi" else -1
        if typ in ("mass","prefix"):
            y=X if typ=="mass" else int(name.split(".")[1])
            ids=n[n<=y]
            rhs=box(y+sgn*checked_prefix(y))
        elif typ=="short":
            _,l,y=name.split(".");l,y=int(l),int(y);h=y-l
            rhs=box(h+sgn*(checked_prefix(y)+checked_prefix(l)))
            if side=="hi":
                other=log_box(math.comb(y,h))
                rhs=Interval(min(rhs.lo,other.lo),min(rhs.hi,other.hi))
            ids=n[(l<n)&(n<=y)]
        elif typ=="AP":
            _,q,a=name.split(".");q,a=int(q),int(a)
            ids=n[n%q==a]
            if math.gcd(q,a)==1:
                phi=sum(math.gcd(q,b)==1 for b in range(q))
                width=ap_widths(X,q,phi)[0]
                rhs=box(X)/phi+sgn*width
            else:
                assert side=="hi"
                rhs=box(X.bit_length())
        else:
            raise ValueError(f"unimplemented active arithmetic row {name}")
        row={i:cap(i,base) for i in ids}
    return row,rhs


def gram_row(H,n,j):
    h=H[j]
    den=2**40
    zero=int(h[0]); row={}
    for i,hi in zip(n,h[1:]):
        if hi:
            row[i]=box(-2*zero*int(hi))/den
    for a,i in enumerate(n):
        for b in range(a,len(n)):
            c=-(1 if a==b else 2)*int(h[a+1])*int(h[b+1])
            if c:
                row[i,n[b]]=box(c)/den
    return row,box(zero**2)/den


def replay(lib,k,rows,H):
    X=lib.X;N=lib.N;base=arithmetic(X)[1]
    ar={r.name:r for r in lib.rows}
    residual={};bound=box(0)
    for (a,b),m in lib.edges.items():
        i,j=lib.nodes[a],lib.nodes[b]
        add(residual,(i,j),int(m)*cap(i,base)*cap(j,base))
    for r in rows:
        group=r["group"];label=r["row"]
        if group=="box.upper":
            continue  # the exact box infimum below prices all these coordinates again
        typ=label.split(".")[0]
        scale=1.
        if typ in ("Y<=x","Y<=z","RLT","tangent"):
            _,i,j=label.split(".");i,j=int(i),int(j)
            coef={(i,j):box(1)};rhs=box(0);side="hi"
            if typ.startswith("Y<="):
                coef[i if typ=="Y<=x" else j]=box(-1)
            else:
                coef[i,j]=box(-1);add(coef,i,1)
                if typ=="RLT":
                    add(coef,j,1);rhs=box(1)
                else:
                    rhs=box(1)/4
        else:
            name,side=label.rsplit(".",1) if group=="inequality" else (label,"eq")
            if typ=="Gram":
                assert side=="hi"
                coef,rhs=gram_row(H,lib.nodes,int(name.split(".")[1]))
                scale=max(1.,rhs.hi/S)
            else:
                coef,rhs=arithmetic_row(N,lib.Q,lib.kind,name,side)
                raw=ar[name]
                assert raw.stage<=k and (side=="eq")== (raw.lo==raw.hi)
                assert math.isfinite(raw.lo if side=="lo" else raw.hi)
                scale=max(1.,*(abs(v) if math.isfinite(v) else 0 for v in (raw.lo,raw.hi)))
                if raw.lo==raw.hi==0:
                    scale=X*math.log(N)
        # Any rational multiplier of the right sign is legitimate. HL and the
        # floating solver's row scales are used only to propose the multiplier.
        m=round(float(r["multiplier"])*lib.hl/scale*10**12)
        if side!="eq":
            assert m<=0
        v=box(-m if side=="lo" else m)/10**12
        bound+=v*rhs
        for key,z in coef.items():
            add(residual,key,-v*z)
    lower=bound.lo+sum(min(0,r.lo) for r in residual.values())
    assert lower>0,(N,k,lib.kind,lower/S)
    return (lower*10**6//S)/10**6


def main():
    grouped=defaultdict(list)
    for fname in ("grid-duals.csv","twins-cut-duals.csv"):
        gram=fname.startswith("twins")
        with (OUT/fname).open() as f:
            for r in csv.DictReader(f):
                key=(int(r["N"]),12 if gram else int(r["Q"]),
                     "twins" if gram else r["target"],8 if gram else int(r["k"]),gram)
                grouped[key].append(r)
    with (OUT/"grid.csv").open() as grid:
        positive={(int(r["N"]),int(r["Q"]),r["target"],int(r["k"]),False)
                  for r in csv.DictReader(grid) if float(r["dual_lower"])>1e-7*float(r["HL"])}
    assert set(grouped)==positive|{(N,12,"twins",8,True) for N in (82,86,88)}
    with (OUT/"interval-duals.csv").open("w") as out:
        wr=csv.writer(out)
        wr.writerow(("N","Q","target","k","Gram_cuts","rigorous_lower_rounded_down"))
        for (N,Q,target,k,gram),rs in grouped.items():
            lib=Library(N,Q,target)
            H=np.load(OUT/f"twins-cuts-{N}.npz")["H"] if gram else None
            wr.writerow((N,Q,target,k,int(gram),replay(lib,k,rs,H)))
    print("verified duals",len(grouped))


if __name__=="__main__":
    main()
