# z-plane profile of one even N:  F_N(z) = sum_{p<N, p odd prime, gcd(p,N)=1} z^{Omega(N-p)}
# c_k = #{p : Omega(N-p)=k}.  Goldbach(N) <=> c_1>0 <=> z=0 is a simple root.
# parity world: c_k -> (1+(-1)^k) c_k, i.e. F(z)+F(-z).
import sys, json, numpy as np
def spf_sieve(n):
    spf = np.zeros(n+1, dtype=np.int32)
    for i in range(2, int(n**0.5)+1):
        if spf[i]==0:
            sl = spf[i*i::i]; sl[sl==0] = i
    z = spf==0; idx = np.nonzero(z)[0]; spf[idx] = idx; spf[0]=0; spf[1]=1
    return spf
def big_omega(n, spf, dist=False):
    Om = np.zeros(n+1, dtype=np.int8)
    m = np.arange(n+1, dtype=np.int32); m[0]=1
    last = np.zeros(n+1, dtype=np.int32)
    while True:
        s = spf[m]; act = m>1
        if not act.any(): break
        if dist: Om += (act & (s!=last)).astype(np.int8)
        else: Om += act.astype(np.int8)
        last = np.where(act, s, last)
        m = np.where(act, m//np.maximum(s,1), m)
    return Om
def run(N, dist):
    spf = spf_sieve(N); Om = big_omega(N, spf, dist)
    isp = (spf==np.arange(N+1)); isp[:2]=False
    p = np.nonzero(isp)[0]; p = p[(p>2) & (p<N-1)]
    p = p[np.gcd(p, N)==1]
    k = Om[N-p]
    c = np.bincount(k).astype(float)
    r = np.roots(c[::-1][:len(c)-1]) if c[0]==0 else np.roots(c[::-1])  # roots of F/z
    r = r[np.argsort(np.abs(r))]
    cf = c.copy(); cf[1::2]=0; cf*=2
    lo = np.nonzero(cf)[0][0]
    rf = np.roots(cf[lo:][::-1]); rf = rf[np.argsort(np.abs(rf))]
    LL = np.log(np.log(N))
    bal = {}
    for rho in (1.0, .5, .25, 1/LL, .5/LL):
        kk = np.arange(len(c)); Fp = (c*rho**kk).sum(); Fm = (c*(-rho)**kk).sum()
        bal[round(rho,4)] = [Fm/Fp, float(np.log(N))**(-2*rho)]
    newton = [c[i]**2/(c[i-1]*c[i+1]) if c[i-1]*c[i+1]>0 else None for i in range(2,len(c)-1)]
    return {"N":N,"kind":"omega" if dist else "Omega","c":c.tolist(),
            "roots_real":[[round(x.real,4),round(x.imag,4)] for x in r],
            "max_imag_over_abs": float(np.max(np.abs(r.imag)/np.abs(r))),
            "roots_parity_world":[[round(x.real,3),round(x.imag,3)] for x in rf[:6]],
            "twisted_over_plain":bal, "newton_ratio_k>=2":newton,
            "c1c3_over_c2sq": c[1]*c[3]/c[2]**2}
for a in sys.argv[1:]:
    N = eval(a)
    for dist in (False, True):
        print(json.dumps(run(N, dist)), flush=True)
