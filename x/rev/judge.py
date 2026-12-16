#!/usr/bin/env python3
"""judge: does a family of readings on the rows x+y=N pin down the prime-pair count?

rows   x in (N/3,2N/3), (x,N)=1, x and y free of primes <= z0.   --prime-x keeps prime x only.
world  a weight w>=0 on the rows. truth is w=1.  G(w)=sum of w over rows with x,y both prime.
family a list of linear readings sum_x w_x f(x).  Built in:
  T1:t        d|x, e|y, squarefree, d*e <= N^t          (two-sided Type I)
  T2:a:b      d|x, e|y, d <= N^a, e <= N^b              (rectangular, exact per pair)
  LAY:K       Omega(x)=k, Omega(y)=l for k,l<=K, rest pooled   (same-layer counts)
  LAYH:K      the same, only layers with both ends composite
  DIV:a:b     w pinned on rows where y has a divisor in [N^a,N^b]   (what Type II on that range gives at best)
  PAR         sum w lambda(x)lambda(y)
  C87         X87 pooled C = C(a(x),2) a(y), a = number of primes <= sqrt N
  py:file:fn  fn(rows) -> list of (name, vector)
verdict
  lp_min/G    least G over worlds matching every reading within tol*sqrt(reading). 0 = dead at this N.
  W           chi2 per reading of the full parity world w=1-lambda(x)lambda(y); ~1 or below = not seen.
  WS          the same for the set world w=4*[Omega(x) even, Omega(y) odd], a genuine subset of the rows.
--shift t     bilinear reading on N-p:  T[m,n]=[N-mn prime], m~N^t, (mn,N)=1.  rho = top singular value after
              removing the local main term (classes of mn mod 2310), over that of T; noise = random floor.  A world 1+lambda(N-p) has rho=1.  rho<eps on a range of t is the missing input.
Run through tools/run-limited.sh. Memory: nnz of the constraint matrix, 12 bytes each.
"""
import sys, json, math, argparse, importlib.util
import numpy as np
from scipy import sparse
from scipy.optimize import linprog


class Rows:
    def __init__(s, N, z0=13, prime_x=False, lo=1/3, hi=2/3):
        s.N, s.z0 = N, z0
        spf = np.zeros(N+1, np.int32)
        for p in range(2, N+1):
            if spf[p] == 0:
                spf[p::p][spf[p::p] == 0] = p
        s.spf = spf
        small = [p for p in range(2, z0+1) if spf[p] == p]
        xs = []
        for x in range(int(N*lo)+1, int(math.ceil(N*hi))):
            y = N-x
            if math.gcd(x, N) > 1 or any(x % p == 0 or y % p == 0 for p in small):
                continue
            if prime_x and spf[x] != x:
                continue
            xs.append(x)
        s.x = np.array(xs)
        s.y = N-s.x
        s.fx = [s.fac(int(v)) for v in s.x]
        s.fy = [s.fac(int(v)) for v in s.y]
        s.Ox = np.array([sum(f.values()) for f in s.fx])
        s.Oy = np.array([sum(f.values()) for f in s.fy])
        s.pp = ((s.Ox == 1) & (s.Oy == 1)).astype(float)
        s.lam = (-1.0)**(s.Ox+s.Oy)
        s.n = len(xs)

    def fac(s, n):
        f = {}
        while n > 1:
            p = int(s.spf[n]); f[p] = f.get(p, 0)+1; n //= p
        return f

    @staticmethod
    def divs(f, cap):
        ds = [1]
        for p in f:
            ds += [d*p for d in ds if d*p <= cap]
        return ds


def fam_pairs(R, ok, capx, capy):
    idx, I, J = {}, [], []
    for r in range(R.n):
        dx, dy = Rows.divs(R.fx[r], capx), Rows.divs(R.fy[r], capy)
        for d in dx:
            for e in dy:
                if ok(d, e):
                    I.append(idx.setdefault((d, e), len(idx))); J.append(r)
    A = sparse.csr_matrix((np.ones(len(I)), (I, J)), shape=(len(idx), R.n))
    return A


def family(R, spec):
    N = R.N
    k = spec.split(':')
    if k[0] == 'T1':
        D = N**float(k[1])
        return fam_pairs(R, lambda d, e: d*e <= D, D, D)
    if k[0] == 'T2':
        a, b = N**float(k[1]), N**float(k[2])
        return fam_pairs(R, lambda d, e: True, a, b)
    if k[0] == 'LAY':
        K = int(k[1]); cx, cy = np.minimum(R.Ox, K+1), np.minimum(R.Oy, K+1)
        key = cx*(K+2)+cy; u, inv = np.unique(key, return_inverse=True)
        return sparse.csr_matrix((np.ones(R.n), (inv, np.arange(R.n))), shape=(len(u), R.n))
    if k[0] == 'LAYH':  # layers with both ends composite only
        K = int(k[1]); cx, cy = np.minimum(R.Ox, K+1), np.minimum(R.Oy, K+1)
        keep = np.where((R.Ox >= 2) & (R.Oy >= 2))[0]
        key = (cx*(K+2)+cy)[keep]; u, inv = np.unique(key, return_inverse=True)
        return sparse.csr_matrix((np.ones(len(keep)), (inv, keep)), shape=(len(u), R.n))
    if k[0] == 'DIV':  # rows with a divisor of y in [N^a,N^b] are pinned: generous form of Type II on that range
        a, b = N**float(k[1]), N**float(k[2])
        keep = [r for r in range(R.n) if any(a <= d <= b for d in Rows.divs(R.fy[r], b))]
        return sparse.csr_matrix((np.ones(len(keep)), (np.arange(len(keep)), keep)), shape=(len(keep), R.n))
    if k[0] == 'PAR':
        return sparse.csr_matrix(R.lam[None, :])
    if k[0] == 'C87':
        r = math.isqrt(N)
        a = lambda f: sum(p <= r for p in f)
        v = np.array([math.comb(a(R.fx[i]), 2)*a(R.fy[i]) for i in range(R.n)], float)
        return sparse.csr_matrix(v[None, :])
    if k[0] == 'py':
        sp = importlib.util.spec_from_file_location('fam', k[1]); m = importlib.util.module_from_spec(sp)
        sp.loader.exec_module(m)
        return sparse.csr_matrix(np.array([v for _, v in getattr(m, k[2])(R)], float))
    raise SystemExit('unknown family '+spec)


def judge(N, fams, z0=13, prime_x=False, tol=0.0, R=None):
    R = R or Rows(N, z0, prime_x)
    A = sparse.vstack([sparse.csr_matrix(np.ones((1, R.n)))]+[family(R, f) for f in fams]).tocsr()
    b = np.asarray(A.sum(1)).ravel()
    G = R.pp.sum()
    out = {'N': N, 'fams': fams, 'rows': R.n, 'readings': A.shape[0], 'nnz': int(A.nnz), 'G': int(G), 'tol': tol,
           'prime_x': prime_x}
    slack = tol*np.sqrt(np.abs(b))
    for name, sgn in (('lp_min', 1), ('lp_max', -1)):
        if tol == 0:
            res = linprog(sgn*R.pp, A_eq=A, b_eq=b, bounds=(0, None), method='highs')
        else:
            res = linprog(sgn*R.pp, A_ub=sparse.vstack([A, -A]), b_ub=np.concatenate([b+slack, -(b-slack)]),
                          bounds=(0, None), method='highs')
        out[name] = None if res.status else round(sgn*res.fun/max(G, 1), 6)
    for nm, w in (('W', 1-R.lam), ('WS', 4.0*((R.Ox % 2 == 0) & (R.Oy % 2 == 1)))):
        dev = A@w-b
        var = float(np.mean(w*w))-1  # noise of a random reweighting with the same values
        if var <= 0:
            continue
        out[nm] = {'G': float(R.pp@w), 'total': round(float(dev[0]/math.sqrt(var*b[0])), 3),
                   'chi2': round(float(np.mean(dev[1:]**2/np.maximum(np.abs(A).power(2)@np.ones(R.n)*var, 1)[1:])) if len(b) > 1 else 0.0, 3)}
    m = out['lp_min']
    out['verdict'] = 'dead' if m is not None and m < 1e-7 else 'alive@N'
    seen = max(out[k]['chi2'] for k in ('W', 'WS') if k in out) > 4
    out['adv'] = 'kills' if seen else ('passes' if out['verdict'] == 'dead' else 'blind')
    return out


def shift(N, t):
    from scipy.sparse.linalg import svds
    M = int(N**t); isp = np.ones(N+1, bool); isp[:2] = False
    for p in range(2, math.isqrt(N)+1):
        if isp[p]:
            isp[p*p::p] = False
    ms = np.array([m for m in range(M, 2*M) if math.gcd(m, N) == 1])
    ns = np.array([n for n in range(N//(4*M), N//(2*M)) if math.gcd(n, N) == 1])
    T = isp[N-np.outer(ms, ns)].astype(np.float32)
    lam = lambda v: np.array([(-1.0)**sum(Rows.fac(F, int(k)).values()) for k in v])
    F = Rows.__new__(Rows); F.spf = np.zeros(2*M+N//(2*M)+2, np.int32)
    for p in range(2, len(F.spf)):
        if F.spf[p] == 0:
            F.spf[p::p][F.spf[p::p] == 0] = p
    d = float(T.mean()); Q = 2310
    cls = np.outer(ms % Q, ns % Q) % Q
    cnt = np.bincount(cls.ravel(), minlength=Q); sm = np.bincount(cls.ravel(), weights=T.ravel(), minlength=Q)
    E = T-(sm/np.maximum(cnt, 1))[cls].astype(np.float32)   # local main term by mn mod 2310 removed
    s0 = float(svds(T, k=1, return_singular_vectors=False)[0]); s1 = float(svds(E, k=1, return_singular_vectors=False)[0])
    noise = math.sqrt(d*(1-d))*(math.sqrt(len(ms))+math.sqrt(len(ns)))
    tw = float(lam(ms)@T@lam(ns))/float(T.sum())
    return {'N': N, 't': t, 'shape': list(T.shape), 'density': round(d, 5), 'main': round(s0, 2), 'err': round(s1, 2),
            'rho': round(s1/s0, 5), 'noise_rho': round(noise/s0, 5), 'rho_over_noise': round(s1/noise, 3),
            'twist': round(tw, 5), 'twist_noise': round(1/math.sqrt(float(T.sum())), 5)}


def selftest():
    r = judge(20000, ['T1:0.3'])
    assert r['verdict'] == 'dead' and r['lp_max'] > 1, r
    r = judge(20000, ['LAY:1'])
    assert abs(r['lp_min']-1) < 1e-6 and r['adv'] == 'kills', r
    r = judge(20000, ['PAR'])
    assert r['W']['chi2'] > 100 and r['WS']['G'] == 0, r
    r = shift(200000, 0.4)
    assert r['rho_over_noise'] < 2 and abs(r['twist']) < 0.08, r
    print('judge selftest ok')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('N', nargs='?', type=int); ap.add_argument('--fam', action='append', default=[])
    ap.add_argument('--z0', type=int, default=13); ap.add_argument('--prime-x', action='store_true')
    ap.add_argument('--tol', type=float, default=0.0); ap.add_argument('--selftest', action='store_true')
    ap.add_argument('--shift', type=float)
    a = ap.parse_args()
    if a.selftest:
        selftest()
    elif a.shift:
        print(json.dumps(shift(a.N, a.shift)))
    else:
        print(json.dumps(judge(a.N, a.fam, a.z0, a.prime_x, a.tol), ensure_ascii=False))
