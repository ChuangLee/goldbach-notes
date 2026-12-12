# Levent round 7: log-concavity of c_k(N)=#{p<=N-2 : omega(N-p)=k} and root-location rescan.
# usage: python3 scan.py NMAX [nrand lo hi]
import numpy as np, sys, json
NMAX=int(sys.argv[1])
extra=[]
if len(sys.argv)>2:
    nr,lo,hi=int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4])
    rng=np.random.default_rng(7); extra=sorted(set((2*rng.integers(lo//2,hi//2,nr)).tolist()))
M=max([NMAX]+extra)
om=np.zeros(M+1,dtype=np.int8); Om=np.zeros(M+1,dtype=np.int8)
isp=np.ones(M+1,dtype=bool); isp[:2]=False
for p in range(2,M+1):
    if isp[p]:
        isp[2*p::p]=False; om[p::p]+=1
        q=p
        while q<=M: Om[q::q]+=1; q*=p
ps=np.nonzero(isp)[0]
def lc_fail(c):
    c=[int(x) for x in c]
    return [k for k in range(1,len(c)-1) if c[k]**2<c[k-1]*c[k+1]]
def stats(N):
    P=ps[:np.searchsorted(ps,N-1)]          # p<=N-2
    m=N-P; w=om[m]
    c=np.bincount(w)
    ev=(Om[m]%2==0); cf=np.bincount(w[ev],minlength=len(c))
    g=c[1:].astype(float); r=np.roots(g[::-1])
    return c,cf,r
res=dict(n=0,lc_fail=[],fake_lc_fail=0,nonreal=0,minabs=(9,0),mindist=(9,0),maxarg_dev=(0,0),minratio2=(9e9,0))
def feed(N,res):
    c,cf,r=stats(N)
    res['n']+=1
    f=lc_fail(c)
    if f: res['lc_fail'].append((N,f,c.tolist()))
    if lc_fail(cf): res['fake_lc_fail']+=1
    if len(r):
        if np.any(np.abs(r.imag)>1e-9*np.maximum(1,np.abs(r))): res['nonreal']+=1
        a=np.abs(r).min(); d=np.abs(r-np.clip(r.real,0,1)).min()
        dev=np.abs(np.pi-np.abs(np.angle(r))).max()   # angular distance from negative real axis
        if a<res['minabs'][0]: res['minabs']=(float(a),N)
        if d<res['mindist'][0]: res['mindist']=(float(d),N)
        if dev>res['maxarg_dev'][0]: res['maxarg_dev']=(float(dev),N)
    if len(c)>3 and c[1]>0 and c[3]>0:
        q=int(c[2])**2/(int(c[1])*int(c[3]))
        if q<res['minratio2'][0]: res['minratio2']=(q,N)
for N in range(6,NMAX+1,2): feed(N,res)
print("ALL EVEN 6..%d"%NMAX); print(json.dumps({k:(v if k!='lc_fail' else (len(v),v[:12])) for k,v in res.items()}))
if extra:
    res2=dict(n=0,lc_fail=[],fake_lc_fail=0,nonreal=0,minabs=(9,0),mindist=(9,0),maxarg_dev=(0,0),minratio2=(9e9,0))
    for N in extra: feed(N,res2)
    print("RANDOM EVEN in [%d,%d)"%(lo,hi)); print(json.dumps({k:(v if k!='lc_fail' else (len(v),v[:12])) for k,v in res2.items()}))
