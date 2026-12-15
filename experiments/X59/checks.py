"""Exact checks for product return, loss of common spectrum, conditional tables.
The finite prime band is a simulator. The widths in FIBRE are asymptotic.
"""
from collections import Counter,defaultdict
from fractions import Fraction as Q
import json,math


def multi(sizes):
    counts=Counter({1:1})
    for s in sizes:
        nxt=Counter()
        for p,w in counts.items():
            for j in range(1,s+1):
                nxt[p*j]+=w
        counts=nxt
    return counts


def dist(num,den):
    return min(num%den,-num%den)


def returns(ks,scale):
    data=multi(ks)
    # A common frequency i/(R H), H=product of the box lengths times the last length.
    # All i in the complete residue system, use symmetry i <-> -i.
    H=math.prod(ks)*scale
    den=H
    arr=[0]*(den//2+1)
    for p,wt in data.items():
        g=math.gcd(den,p)
        d=den//g
        v=pow(p//g,-1,d)
        for h in range(-d//scale-1,d//scale+1):
            if abs(h)*scale>d:continue
            i=h*v%d
            for t in range(i,len(arr),d):
                arr[t]+=wt
    # Independent direct checks including the central, remote, and mixed frequencies.
    for i in sorted({0,1,2,den//2,den//3,den//5,den//19,*range(4,len(arr),31)}):
        assert arr[i]==sum(w for p,w in data.items() if dist(p*i,den)*scale<=den)
    maj=[]
    for i,w in enumerate(arr):
        if w*5>=math.prod(ks)*2:
            best=min((dist(i*d,den),d) for d in range(1,17))
            maj.append((best[0],best[1],i,w))
    assert maj
    # Remove common-spectrum assumption: each prefix chooses a rational with
    # denominator equal to its product. All hit exactly, many evade d<=16.
    missed=sum(w for p,w in data.items() if min(dist(d,p)*den for d in range(1,17))>p*max(t[0] for t in maj))
    return dict(box=ks,last=scale,frequencies=den,distinct_products=len(data),
                tuples=sum(data.values()),max_multiplicity=max(data.values()),
                half_circle_dense_points=len(maj),max_small_denominator=max(t[1] for t in maj),
                max_scaled_error=max(t[0] for t in maj),max_witness=max(maj),
                moving_frequencies_missed=missed)


def records(N,low,high,k,role):
    top=math.isqrt(N)
    pmax=[1]*N
    co=list(range(N))
    omega=bytearray(N)
    for p in range(2,N):
        if pmax[p]!=1:
            continue
        for x in range(p,N,p):
            pmax[x]=p
        v=p
        while v<N:
            if low<p<=high:
                for x in range(v,N,v):
                    omega[x]+=1
                    co[x]//=p
            else:
                for x in range(v,N,v):
                    omega[x]+=1
            v*=p
    # Bottom-up trial check. An independent exact count for a central branch.
    for x in range(1,N,max(1,N//101)):
        n=x;b=1;t=0;largest=1
        for j in range(2,math.isqrt(x)+2):
            while n%j==0:
                n//=j
                largest=j
                t+=1
                if low<j<=high:b*=j
        if n>1:
            largest=n;t+=1
            if low<n<=high:b*=n
        assert (t,x//b,largest)==(omega[x],co[x],pmax[x])
    X=[n for n in range(1,N,2) if N<4*n<3*N]
    Y=[N-n for n in X]
    assert len(X)==len(Y)
    # Same right marginal, all true pairs erased, same residues mod 30.
    pairs=[];supplies=defaultdict(list)
    for i,(n,y) in enumerate(zip(X,Y)):
        if omega[n]==1 and omega[y]==1:pairs.append(i)
        elif omega[n]>1 and omega[y]>1:supplies[n%30].append(i)
    perm=list(range(len(X)))
    for i in pairs:
        j=supplies[X[i]%30].pop()
        perm[i],perm[j]=j,i
    assert sorted(perm)==list(range(len(X)))
    assert all((x+Y[j]-N)%30==0 for x,j in zip(X,perm))
    def read(ids):
        groups=defaultdict(Counter)
        for x,j in zip(X,ids):
            y=Y[j]
            groups[co[x]][(omega[x]%k,int(pmax[y]>top),omega[y]%k)]+=1
        # TV of conditional label distribution against product with the observed high rate.
        z=sum(1 for y in Y if pmax[y]>top)
        nn=len(X)
        num=0;one=0;big=0;bign=0;bigrows=0
        for a,C in groups.items():
            m=sum(C.values())
            diff=sum(abs(nn*k*k*C[i,h,j]-m*(z if h else nn-z))
                for i in range(k) for j in range(k) for h in range(2))
            num+=diff
            if m==1:one+=1
            if m>=12:
                big+=diff;bign+=1;bigrows+=m
        ans=Q(num,2*nn*nn*k*k)
        return dict(cells=len(groups),singletons=one,exact_tv=str(ans),tv=float(ans),
                    large_groups=bign,large_rows=bigrows,
                    large_tv=round(big/(2*nn*bigrows*k*k),10) if bigrows else None)
    C=read(range(len(X)));B=read(perm)
    assert not any(omega[x]==omega[Y[j]]==1 for x,j in zip(X,perm))
    assert abs(Q(C['exact_tv'])-Q(B['exact_tv']))<=Q(2*len(pairs),len(X))
    return dict(N=N,role=role,prime_band=[low,high],k=k,rows=len(X),
                prime_pairs=len(pairs),after=0,changed=2*len(pairs),true=C,swapped=B,
                tv_change_bound=str(Q(2*len(pairs),len(X))))


def main():
    return dict(frequency=[returns(s,h) for s,h in [([6,8],20),([11,12],29),([7,8,9],31),([6,9,10,11],41)]],
              labels=[records(n,a,b,k,role) for n,a,b,k,role in [
                    (30030,3,47,2,'wheel'),(524288,3,47,2,'power'),
                    (1000034,7,89,3,'holdout-large-band'),(1428578,13,59,2,'holdout-narrow-band')]],
              assumption='Exact finite strip-only test. Conditional TV uses the empirical frequency of exceeding sqrt(N), with uniform residues. Removing true pairs preserves both marginals and sums mod 30, not the exact sum.')


if __name__=='__main__':
    print(json.dumps(main(),indent=2))
