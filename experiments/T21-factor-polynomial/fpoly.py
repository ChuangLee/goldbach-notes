import numpy as np, sys
def run(N):
    sp=np.zeros(N+1,dtype=np.int32)  # omega
    isp=np.ones(N+1,dtype=bool); isp[:2]=False
    for p in range(2,N+1):
        if isp[p]:
            isp[2*p::p]=False
            sp[p::p]+=1
    ps=np.nonzero(isp)[0]; ps=ps[ps<N-1]
    w=sp[N-ps]
    c=np.bincount(w)
    lam_even=np.bincount(w[w%2==0],minlength=len(c))
    # g(y)=sum_{k>=1} c_k y^{k-1}
    g=c[1:]
    r=np.roots(g[::-1].astype(float))
    lc=[(int(c[k])**2>=int(c[k-1])*int(c[k+1])) for k in range(2,len(c)-1)]
    print("N",N,"c",c.tolist())
    print(" roots of g:",np.round(np.sort_complex(r),3).tolist())
    print(" max|Im|/|root|:",max(abs(r.imag)/abs(r)), " min dist to [0,1]:",min(abs(r-np.clip(r.real,0,1))), "logconcave:",all(lc))
    # Poisson-binomial reconstruction check: P(X=0) vs prod
    m=w.mean()-1; v=w.var(); print(" mean X",m," var",v," p2=mean-var",m-v, " c1/pi",c[1]/len(ps))
for N in map(int,sys.argv[1:]): run(N)
