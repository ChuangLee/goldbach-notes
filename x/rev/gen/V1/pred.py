"""V1 primitives. Use tools/run-limited.sh for evaluation from the repository root."""
import os
import sys
sys.dont_write_bytecode = True
for _key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_key] = '1'
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import json
import math
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'pred'))
import lib

LO, HI = 65536, 262144
TH = (2, 3, 4, 5)       # tenths
TW = (0, 1, 2, 3)
US = (3, 4, 5, 6, 8)
TS = ('1/4', '1/3', '1/2', '2/3', '1')
WORLDS = ('real','liouville','random','rough','hole')
# Dense separation for (B-L-2*C3)/2 at theta=.5, u=3,4,5. Both the
# minimum relative radius and the minimum normalized mass enter the panel.
DENSE_EXTREMA = (80348, 81106, 144128, 153376, 253508)

def sample(lo, hi):
    lo += lo % 2
    hi -= hi % 2
    if hi < lo:
        return []
    size = (hi - lo) // 2 + 1
    if size <= 256:
        return list(range(lo, hi + 1, 2))
    rng = np.random.default_rng(20261211)
    edges = np.arange(257, dtype=np.int64) * size // 256
    ns = {lo + 2 * int(rng.integers(a, b)) for a, b in zip(edges, edges[1:])}
    ns.update((lo, hi))
    ns.update(range((lo + 30029) // 30030 * 30030, hi + 1, 30030))
    if (lo,hi)==(LO,HI):
        ns.update(DENSE_EXTREMA)
    return sorted(ns)


def iroot(n, k):
    a = int(n ** (1 / k))
    while (a + 1) ** k <= n:
        a += 1
    while a ** k > n:
        a -= 1
    return a


def level(n, tenths):
    return iroot(n ** tenths, 10)


@lru_cache(maxsize=1)
def tau_table(x):
    s = lib.sieve(x)
    mf = s['mf']
    exp = np.zeros(x + 1, dtype=np.uint8)
    tau = np.ones(x + 1, dtype=np.int32)
    sf = np.ones(x + 1, dtype=bool)
    for m in range(3, x + 1, 2):
        q = int(mf[m]); r = m // q
        e = int(exp[r]) if r > 1 and mf[r] == q else 0
        exp[m] = e + 1
        tau[m] = tau[r] // (e + 1) * (e + 2)
        sf[m] = sf[r] and e == 0
    return sf, tau % 4


@lru_cache(maxsize=10000)
def rosser(z, D, upper):
    """Odd Rosser weights, beta=2. An omitted first prefix has negative
    Möbius sign in the upper sieve, positive sign in the lower sieve."""
    if not upper and z > D:
        return ()
    primes = lib._S['primes']
    ps = primes[(primes > 2) & (primes <= z)].tolist()
    terms = [(1, 1)]
    def visit(d, stop, sign):
        for i in range(stop):
            q = ps[i]; new = d * q
            if new > D or ((sign < 0) == upper and new * q * q >= D):
                break
            terms.append((new, sign))
            visit(new, i, -sign)
    visit(1, len(ps), -1)
    return tuple(terms)


@lru_cache(maxsize=256)
def wheel(z, D):
    terms = [(1, 1)]; prod = 1
    for p in lib._S['primes']:
        q = int(p)
        if q == 2:
            continue
        if q > z or prod * q > D:
            break
        terms += [(d * q, -v) for d, v in terms]
        prod *= q
    return tuple(terms)


class Data:
    def __init__(self, lo, hi, world, ns=None):
        s = lib.sieve(hi); sf, tau = tau_table(hi)
        self.ns = sample(lo, hi) if ns is None else list(ns)
        self.n = len(self.ns)
        self.pi = np.searchsorted(s['primes'], self.ns, side='right')
        self.h = np.array([density_unit(n) for n in self.ns])
        self.D = level(hi, max(TH))
        self.i = np.zeros((self.n, self.D + 1)); self.tw = self.i.copy()
        self.layers = {u: np.zeros((self.n, u)) for u in US}
        self.all_k = np.zeros((self.n, hi.bit_length() + 1))
        self.tau = np.zeros((self.n, 5))
        self.central = np.zeros((self.n, 5))  # M,L,C2,C3,S(.5) on fifth-root central support
        self.zs = {u: [iroot(n, u) for n in self.ns] for u in US}
        self.levels = {a: [level(n, a) for n in self.ns] for a in set(TH + TW)}
        buf = np.zeros(hi + 1, dtype=np.int8); signed = buf.copy()
        for i, n in enumerate(self.ns):
            c = lib.ctx(n, world); m, w, k = c['m'], c['w'], c['Om']
            buf[:n] = 0; signed[:n] = 0
            buf[m] = w; signed[m] = w * c['lam']
            for d in range(1, level(n, 5) + 1, 2):
                self.i[i,d] = buf[d:n:2*d].sum()
                if d <= self.levels[3][i]:
                    self.tw[i,d] = signed[d:n:2*d].sum()
            self.all_k[i] = np.bincount(k, weights=w, minlength=self.all_k.shape[1])
            self.tau[i,0] = w[sf[m]].sum()
            self.tau[i,1:] = np.bincount(tau[m], weights=w, minlength=4)
            for u in US:
                rough = c['mf'] > self.zs[u][i]
                self.layers[u][i] = np.bincount(k[rough], weights=w[rough], minlength=u)
                if u == 5:
                    v = rough & lib.cen(c)
                    C = np.bincount(k[v], weights=w[v], minlength=5)
                    self.central[i] = (sum(C), C @ (-1.)**np.arange(5), C[2], C[3], C @ (-.5)**np.arange(5))

    def sums(self, key):
        tag, *arg = key
        if tag == 'I':
            return self.i[:,arg[0]]
        if tag == 'T':
            return self.tw[:,arg[0]]
        if tag == 'C':
            u, k = arg
            return self.layers[u][:,k] if k < u else np.zeros(self.n)
        if tag == 'D':
            u, t = arg
            C = self.layers[u] if u else self.all_k
            return C @ (-float(Fraction(t))) ** np.arange(C.shape[1])
        if tag == 'tau':
            return self.tau[:,arg[0]]
        raise KeyError(key)

def density_unit(n):
    # Singular series for even n. Remove 2 before the odd trial divisions.
    a = n
    while a % 2 == 0:
        a //= 2
    c = 1.320323631693739
    q = 3
    while q*q <= a:
        if a % q == 0:
            c *= (q-1)/(q-2)
            while a % q == 0:
                a //= q
        q += 2
    if a > 1:
        c *= (a-1)/(a-2)
    return c*n/math.log(n)**2

@lru_cache(maxsize=24000)
def pruned(z, D, upper, local):
    """Best Buchstab prefix pruning for the local product measure. Coefficients
    use only (z,D,gcd(N,30030)), including for moduli where p|N is exceptional.
    R_i = 1 - sum_{j<i} x_j R_j. Every omitted lower subtree is bounded by 0.
    The product law chooses between valid bounds and contributes no open leaf.
    """
    primes=lib._S['primes']
    ps=primes[1:np.searchsorted(primes,z,'right')].tolist()
    def visit(d,i,up):
        if not up and i and d*ps[i-1]>D:
            return 0.,()
        total=1.; terms=[(d,1)]
        for j,q in enumerate(ps[:i]):
            if d*q>D: break
            val,child=visit(d*q,j,not up)
            if local%q: total-=val/(q-1)
            terms.extend((e,-c) for e,c in child)
        if not up and total<=0: return 0.,()
        return total,tuple(terms)
    return visit(1,len(ps),upper)[1]

# Lazy imports also support loaders that address this file via spec_from_file_location.
if str(HERE) not in sys.path:
    sys.path.insert(0,str(HERE))


def exact_sum(data,i,key):
    if key[0]=='D':
        _,u,t=key
        c=data.layers[u] if u else data.all_k
        return sum(int(count)*(-Fraction(t))**k for k,count in enumerate(c[i]) if count)
    return Fraction(int(data.sums(key)[i]))


@lru_cache(maxsize=1)
def conditions():
    return json.loads((HERE/'conditions.json').read_text())


@lru_cache(maxsize=1)
def panel(lo,hi,world):
    return Data(lo,hi,world)


@lru_cache(maxsize=64)
def compare_group(name,lo,hi,world):
    g=conditions()[name]; data=panel(lo,hi,world)
    return evaluate(g,data)


def check_cells(group):
    from model import BRACKETS,cell_table
    at=tuple(tuple(a) for a,x in group['program']); coeff=[Fraction(x) for a,x in group['program']]
    if any(c<0 for a,c in zip(at,coeff) if a[0] in BRACKETS):
        raise ValueError('negative lower-bound multiplier')
    a,b,u=group['levels']; cells=cell_table(at,a,min(a,b) if b is not None else -1,u)
    slack=min(r[-1]-sum(c*v for c,v in zip(coeff,r)) for r in cells)
    if slack<0: raise ValueError('pointwise certificate failed')
    return float(slack)


def evaluate(g,data):
    from model import coefficient_map
    at=[tuple(a) for a,x in g['program']]; coeff=[Fraction(x) for a,x in g['program']]
    u=g['levels'][2]; delta=float(Fraction(g['radius'])); H0=density_unit(g['reference_N'])
    floor0=float(Fraction(g['reference_I'])); unit=float(Fraction(g['quantum']))
    cellslack=check_cells(g)
    refs=[(tuple(j['key']),float(Fraction(j['a'])),float(Fraction(j['gain0']))) for j in g['open']]
    s=lib._S; left=np.searchsorted(s['primes'],np.array(data.ns)-1,side='left')-1
    weight=np.divide(data.i[:,1],left,out=np.zeros(data.n),where=left>0)
    h=data.h*weight; ratio=h/H0; I=np.zeros(data.n)
    for i,n in enumerate(data.ns):
        raw=coefficient_map(at,coeff,n,u)
        I[i]=sum(float(c)*data.i[i,key[1]] for key,c in raw.items() if key[0]=='I')
        if {key:float(c) for key,c in raw.items() if key[0]!='I'}!={key:c for key,c,v in refs}:
            raise ValueError('primitive ledger changed')
    drift=I-floor0*ratio-unit*weight
    values=[]; gains=[]
    for j,(key,c,g0) in enumerate(refs):
        gain=c*data.sums(key); gains.append(gain)
        val=gain-(g0-delta*abs(g0))*ratio
        if j==g['pivot']: val=val+drift
        values.append(val)
    phi=I+sum(gains)
    if not np.allclose(sum(values),phi-unit*weight,rtol=1e-10,atol=1e-8):
        raise ArithmeticError('calibrated split did not telescope')
    denom=np.where(h>0,h,1.)
    def result(v,ok):
        return [data.n,int(np.count_nonzero(~ok)),float(min(v)) if len(v) else None]
    # The strict reserve is q*W; individual open inequalities are closed.
    oks=[v>=-1e-10 for v in values]
    known=(weight>0) & (cellslack>=0)
    parts=[result(v/denom,ok) for v,ok in zip(values,oks)]
    joint=np.logical_and.reduce([known,*oks])
    if np.any(joint & (phi<=0)): raise ArithmeticError('strict transfer failed')
    return {'and':result(np.min(values,axis=0)/denom,joint),'k':result(np.minimum(1+cellslack,weight),known),
            'open':parts,'positive':result(phi/data.pi,phi>0)}


def node_dispatch(node,lo,hi,world):
    if world not in lib.WORLDS: raise ValueError(world)
    lo=max(4,lo)
    if lo+(lo%2)>hi: return [0,0,None]
    for name,g in conditions().items():
        ids=g['nodes']
        if node in ids:
            r=compare_group(name,lo,hi,world); j=ids.index(node)
            if j==0: return r['and']
            if j==1: return r['k']
            return r['open'][j-2]
    raise KeyError(node)


def _predicate(name):
    def predicate(N_lo,N_hi,world):
        return node_dispatch(name,N_lo,N_hi,world)
    predicate.__name__=name
    return predicate


# Nodes have exactly the public three-argument predicate signature.
def __getattr__(name):
    if name.startswith('G1_') and name in {v for g in conditions().values() for v in g['nodes']}:
        f=_predicate(name); globals()[name]=f; return f
    raise AttributeError(name)
