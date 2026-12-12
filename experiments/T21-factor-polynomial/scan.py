import numpy as np, sys
M=int(sys.argv[1])
om=np.zeros(M+1,dtype=np.int16); isp=np.ones(M+1,dtype=bool); isp[:2]=False
for p in range(2,M+1):
    if isp[p]:
        isp[2*p::p]=False; om[p::p]+=1
ps=np.nonzero(isp)[0]
def roots(c):
    c=np.trim_zeros(np.array(c,dtype=float),'b')
    k0=next(i for i,x in enumerate(c) if x!=0)
    return k0,np.roots(c[k0:][::-1])
def test(Ns,label,odd_only=False):
    bad=[];mind=9
    for N in Ns:
        q=ps[ps<N-1]
        if odd_only: q=q[q>2]
        c=np.bincount(om[N-q])
        k0,r=roots(c)
        if len(r)==0: continue
        im=max(abs(r.imag)/np.maximum(abs(r),1e-300))
        if im>1e-7: bad.append((N,c.tolist()))
        mind=min(mind,min(abs(r)))
    print(label,"tested",len(Ns),"non-real-rooted:",len(bad),"min |root|:",mind); print("  first bad:",bad[:6])
test(range(6,20001,2),"shifted primes, even N<=20000")
test(range(7,6001,2),"shifted primes, odd N<=6000")
rng=np.random.default_rng(1)
test(sorted(set((rng.integers(M//4,M//2,300)*2).tolist())),"shifted primes, 300 random even N in [M/2,M]")
# unshifted: sum_{n<=x} y^omega(n)
bad=[]
for x in list(range(10,3000,7))+[10**4,10**5,10**6,M]:
    c=np.bincount(om[2:x+1]); k0,r=roots(c)
    if len(r) and max(abs(r.imag)/abs(r))>1e-7: bad.append(x)
print("unshifted n<=x: bad x:",bad[:20],len(bad))
# false world: only p with lambda-like parity omega(N-p) even
N=M-(M%2); q=ps[ps<N-1]; w=om[N-q]; c=np.bincount(w); c2=c.copy(); c2[1::2]=0
print("false world (even omega only) N=",N, "roots:",np.round(roots(c2)[1],3).tolist())
# twin analogue: omega(p+2)
c=np.bincount(om[ps[ps<M-2]+2]); print("omega(p+2), p<M:",c.tolist(), np.round(roots(c)[1],3).tolist())
