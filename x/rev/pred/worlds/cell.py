# x/rev/pred/worlds/cell.py -- fake worlds as programs: selector c_W(m) on the reflected end m=N-p that depends only on the cell of m.
#   cell(m) = sorted tuple of floor(G*log(q)/log(N)) over the prime factors q of m (with multiplicity); primes: c_W=0.
#   table: x/rev/pred/worlds/cell_<N>_<th2>.json  {"N","th2","G","cap","w":{cellkey: weight}}  written by gen/R4/wall.py (LP optimum over cell-constant worlds)
#   p3(N,th2): closed-form world of the odd-layer hiding law: c=0 on primes, 1+1/c3 on m=p1p2p3 with all p_i>N^th2, 1 elsewhere.
import json, os, math, numpy as np
H = os.path.dirname(os.path.abspath(__file__))
def factors(m, mf):
    out = []; m = int(m)
    while m > 1: q = int(mf[m]); out.append(q); m //= q
    return out
def key(m, mf, N, G=10):
    lg = math.log(N); return ",".join(str(int(G * math.log(q) / lg)) for q in factors(m, mf))
def selector(N, th2, m, isp, mf):
    T = json.load(open(os.path.join(H, "cell_%d_%g.json" % (N, th2)))); return np.array([0.0 if p else T["w"].get(key(v, mf, N, T["G"]), 1.0) for v, p in zip(m, isp)])
def p3(N, th2, m, isp, mf, Om):
    y = N ** th2; r = np.array([(not p) and Om[v] == 3 and mf[v] > y for v, p in zip(m, isp)]); c3 = r.sum() / max(isp.sum(), 1)
    return np.where(isp, 0.0, np.where(r, 1 + 1 / max(c3, 1e-12), 1.0)), float(c3)
