# detail pass: where LC fails, curvature ratio c2^2/(c1 c3) two-sided, roots in right half-plane
import numpy as np, sys
NMAX=int(sys.argv[1])
om=np.zeros(NMAX+1,dtype=np.int8); isp=np.ones(NMAX+1,dtype=bool); isp[:2]=False
for p in range(2,NMAX+1):
    if isp[p]: isp[2*p::p]=False; om[p::p]+=1
ps=np.nonzero(isp)[0]
tail_only=0; nontail=[]; rhp=[]; rmax=(0,0); rmin=(9e9,0); rmaxL=(0,0); rminL=(9e9,0)
for N in range(6,NMAX+1,2):
    c=[int(x) for x in np.bincount(om[N-ps[:np.searchsorted(ps,N-1)]])]
    d=len(c)-1
    f=[k for k in range(2,d) if c[k]**2<c[k-1]*c[k+1]]
    if f:
        if all(c[k+1]<=3 for k in f): tail_only+=1
        else: nontail.append((N,f,c))
    r=np.roots(np.array(c[1:][::-1],dtype=float))
    if len(r) and r.real.max()>0: rhp.append((N,complex(r[r.real.argmax()]),c))
    if d>=3 and c[1]*c[3]>0:
        q=c[2]**2/(c[1]*c[3])
        if q>rmax[0]: rmax=(q,N)
        if q<rmin[0]: rmin=(q,N)
        if N>=NMAX//2:
            if q>rmaxL[0]: rmaxL=(q,N)
            if q<rminL[0]: rminL=(q,N)
print("LC failures with c_{k+1}<=3 (tail):",tail_only," other:",len(nontail),nontail[:10])
print("N with a root of F/y in Re>0:",len(rhp)); print(rhp[:6]); print(rhp[-3:])
print("c2^2/(c1 c3): min",rmin,"max",rmax," on N>=NMAX/2: min",rminL,"max",rmaxL)
