# P_N(t,s) = sum_{a+b=N} t^Omega(a) s^Omega(b) = sum c_ij t^i s^j.   Goldbach(N) <=> c_11 > 0.
# marginals m_i = #{a<N: Omega(a)=i} are known unconditionally; kappa_ij = c_ij*(N-1)/(m_i m_j) is the copula.
# memory: int8 array of N -> few MB
import numpy as np, json, sys, math
def omega(N):
    Om=np.zeros(N+1,dtype=np.int8); rem=np.arange(N+1,dtype=np.int64)
    for p in range(2,N+1):
        if rem[p]==p and Om[p]==0 or (p*p>N and False):
            pass
    # simple sieve
    Om[:]=0
    isp=np.ones(N+1,dtype=bool); isp[:2]=False
    for p in range(2,int(N**.5)+1):
        if isp[p]: isp[p*p::p]=False
    for p in np.nonzero(isp)[0]:
        q=int(p)
        while q<=N:
            Om[q::q]+=1; q*=int(p)
    return Om
def run(N,K=7):
    Om=omega(N); a=np.arange(1,N); x=Om[a].astype(int); y=Om[N-a].astype(int)
    ok=(x>=1)&(y>=1)&(x<=K)&(y<=K)
    c=np.zeros((K+1,K+1)); np.add.at(c,(x[ok],y[ok]),1)
    m=np.bincount(Om[1:N].astype(int),minlength=K+1)[:K+1].astype(float)
    k=c[1:,1:]*(N-1)/np.outer(m[1:],m[1:])
    sv=np.linalg.svd(k,compute_uv=False)
    # parity split: mass on i+j even vs odd, and Chowla-type sum
    lam=((-1.0)**(x+y)).sum()/(N-1)
    return dict(N=N,c11=int(c[1,1]),kappa=np.round(k,4).tolist(),sv=np.round(sv/sv[0],5).tolist(),chowla=round(lam,6),
                det2=round(float(k[0,0]*k[1,1]/(k[0,1]*k[1,0])),5),det3=round(float(k[0,0]*k[2,2]/(k[0,2]*k[2,0])),5))
out=[run(N) for N in (2**20,2**20+2,10**6,1021020,2*10**6+2)]
json.dump(out,open(sys.argv[1],'w'),indent=0)
for o in out:
    print(o['N'],'c11',o['c11'],'chowla',o['chowla'],'sv',o['sv'][:4],'k11k22/k12k21',o['det2'],'k11k33/k13k31',o['det3'])
    for r in o['kappa'][:5]: print('   ',r[:6])
