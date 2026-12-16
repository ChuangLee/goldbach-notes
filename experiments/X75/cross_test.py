#!/usr/bin/env python3
"""核对固定物理地址上的短长分离、奇偶半截、交换与错位。"""
from collections import Counter
from math import isqrt, log
from pathlib import Path
import json

def tables(N):
    sp = list(range(N+1))
    for p in range(2,isqrt(N)+1):
        if sp[p] == p:
            for a in range(p*p,N+1,p):
                if sp[a] == a:
                    sp[a] = p
    mu = [1]*(N+1)
    omega = [0]*(N+1)
    pp = [0]*(N+1)
    for a in range(2,N+1):
        p = sp[a]
        d = a//p
        mu[a] = 0 if d%p == 0 else -mu[d]
        omega[a] = omega[d]+1
        pp[a] = max(pp[d],p)
    return sp,mu,omega,pp

def sample(N,z):
    sp,mu,omega,pp = tables(N)
    lx = [0]+[log(i) for i in range(1,N+1)]
    A = [0.]*(N+1)
    B = [0.]*(N+1)
    lam = [0.]*(N+1)
    residual = Counter()
    pairs = Counter()
    sectors = Counter()
    records = {}
    for d in range(1,N+1):
        if not mu[d]:
            continue
        for n in range(d,N+1,d):
            if n < 2 or sp[n]<=z:
                continue
            side = A if d*d<=n else B
            side[n] += mu[d]*(lx[n]/2-lx[d])
    square = [0.]*(N+1)
    prime = [0.]*(N+1)
    semi = [0.]*(N+1)
    hi = [0.]*(N+1)
    C = [0.]*(N+1)
    for n in range(2,N+1):
        if sp[n]<=z:
            continue
        if sp[n]==pp[n]:
            lam[n]=lx[sp[n]]
        if sp[n]==n:
            prime[n]=lx[n]
        assert abs(A[n]+B[n]-lam[n]) < 3e-11
        C[n]=A[n]-lam[n]/2
        if not mu[n]:
            square[n]=C[n]
        elif mu[n]<0:
            assert abs(C[n])<3e-11
        elif omega[n]==2:
            semi[n]=lx[sp[n]]
            assert abs(C[n]-semi[n])<3e-11
        elif pp[n]**2>n:
            assert abs(C[n])<3e-11
        else:
            hi[n]=C[n]
            sg = ('+' if C[n]>0 else '-') if abs(C[n])>1e-10 else '0'
            key = f'k{omega[n]}{sg}'
            sectors[key]+=1
            if key not in records and sg!='0':
                t=n
                factors=[]
                while t>1:
                    factors.append(sp[t])
                    t//=sp[t]
                records[key]=[n,factors,C[n]]
    arrs={'A':A,'B':B,'L':lam,'P':prime,'C':C,'2':semi,'4+':hi,'sq':square}
    indices=range((N+3)//4,3*N//4+1)
    for key in ['PP','LL','AL','LA','AA','BB','CC','CL','22','2|4+','4+|2','4+|4+','sq|C','2|sq','4+|sq']:
        k,l=key.split('|') if '|' in key else key
        pairs[key]=sum(arrs[k][n]*arrs[l][N-n] for n in indices)/len(indices)
    residual['decomp']=pairs['LL']-pairs['AL']-pairs['LA']+pairs['AA']-pairs['BB']
    residual['center']=pairs['CC']-pairs['AA']+.5*(pairs['AL']+pairs['LA'])-.25*pairs['LL']
    residual['split']=pairs['CC']-sum(pairs[k] for k in ['22','2|4+','4+|2','4+|4+','sq|C','2|sq','4+|sq'])
    assert max(map(abs,residual.values()))<1e-9
    loc=1.
    for p in range(2,N+1):
        if sp[p]==p:
            loc *= p/(p-1) if N%p==0 else 1-1/(p-1)**2
    return dict(N=N,z=z,interval_units=[1,3,4],n=len(indices),product_cut_N=loc,means=dict(pairs),
                diff=dict(residual),counts=dict(sectors),examples=records)

def transpose(N):
    sp,mu,omega,pp=tables(N)
    left=0.
    trans=0.
    bad=0.
    cnt=0
    hist=Counter()
    edges=Counter()
    E=0
    witness=None
    for n in range(2,14):
        for s in range(2,14):
            line=[(m,(N-m*n)//s) for m in range(isqrt(N)+1,N//n) if (N-m*n)%s==0 and (N-m*n)//s>isqrt(N)]
            if not line:
                continue
            from math import gcd
            if gcd(n,s)!=1:
                continue
            f=lambda m,r:mu[m]*mu[r]
            left+=sum(f(*w) for w in line)**2
            for m,r in line:
                for u,v in line:
                    assert (u-m)%s==0
                    j=(u-m)//s
                    assert v==r-j*n
                    assert u*r-m*v==j*N
                    if j:
                        assert (u-m)%j==0 and (r-v)%j==0
                        assert (r-v)//j==n and (u-m)//j==s
                        E+=1
                        edges[(m,v)]+=1
                        if witness is None and abs(j)>1 and mu[m]*mu[u]*mu[v]*mu[r]:
                            witness=dict(n=n,s=s,m=m,r=r,u=u,v=v,j=j)
                    trans+=f(m,v)*f(u,r)
                    bad+=f(m,v)*f(u,r+1)
                    cnt+=1
    assert left==trans
    assert left!=bad
    for degree in edges.values():
        hist[int(degree)]+=1
    return dict(N=N,all_pairs=cnt,offdiag=E,original=left,swapped=trans,moved_one=bad,degree=hist,real_edge=witness)

if __name__=='__main__':
    rows=[sample(N,z) for N,z in [(2**14,1),(2**16,1),(2**17,3),(200002,1),(2**19,5),(600006,3)]]
    swaps=[transpose(N) for N in (997,1024,1690,2002)]
    out=dict(real=rows,swap=swaps,scale='pair sums divided by physical interval count; finite only')
    Path('cross_test.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n')
    print([(r['N'],round(r['means']['22'],3),round(r['means']['2|4+'],3),round(r['means']['CC'],3)) for r in rows])
    print([(s['N'],s['offdiag'],s['original'],s['moved_one']) for s in swaps])
