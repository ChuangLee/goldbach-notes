# R22: layer view of N-p. (a) F_N(rho)=sum_p rho^Omega(N-p), parity ratio F(-rho)/F(rho) vs L^(-2 rho)
# (b) mark-free share inside each exact layer Omega=k vs (1-th)^(k-1), th = loglog share of the band
import numpy as np, sys, json, math
def run(N, lo, hi):
    om = np.zeros(N+1, dtype=np.int8); rem = np.arange(N+1, dtype=np.int32)
    marked = np.zeros(N+1, dtype=bool)
    isp = np.ones(N+1, dtype=bool); isp[:2] = False
    r = int(N**.5)+1
    for p in range(2, r):
        if isp[p]:
            isp[p*p::p] = False
            q = p
            while q <= N:
                om[q::q] += 1; rem[q::q] //= p; q *= p
            if lo <= p <= hi: marked[p::p] = True
    om[rem > 1] += 1          # one prime factor above sqrt(N)
    primes = np.nonzero(isp)[0]; primes = primes[primes > 2]
    n = N - primes; n = n[n > 1]
    o = om[n].astype(np.int64); mk = marked[n]
    L = math.log(N); out = {"N": N, "L": round(L, 3), "band": [lo, hi], "rows": int(len(n))}
    out["F"] = {}
    for rho in (.25, .5, .75, 1.0):
        fp = float(np.sum(rho**o)); fm = float(np.sum((-rho)**o))
        out["F"][str(rho)] = {"ratio": round(fm/fp, 5), "L^-2rho": round(L**(-2*rho), 5)}
    th = (math.log(math.log(hi)) - math.log(math.log(lo))) / math.log(L)
    out["th_eff"] = round(th, 4); out["layers"] = {}
    for k in range(1, 8):
        s = o == k; c = int(s.sum())
        if c: out["layers"][k] = {"count": c, "markfree": round(float((~mk[s]).sum())/c, 4), "model": round((1-th)**(k-1), 4)}
    return out
res = [run(2**22, 11, 97), run(2**24, 11, 97), run(2**24, 11, 1021)]
json.dump(res, open(sys.argv[1], "w"), indent=1); print(json.dumps(res))
