"""job 40. Emit lp_cap.py rows to stdout. No append on replay."""
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.optimize import linprog

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'x/rev/pred'))
import lib

GRID = (0, .1, .2, .25, .3, .325, .35, .375, .4, .425, .45, .475, .5)


def assemble(n):
    s = lib.sieve(n)
    c = lib.ctx(n, 'real')
    mc = c['m'][~c['isp']]
    mp = c['m'][c['isp']]
    pos = np.full(n + 1, -1, np.int32)
    pos[mc] = np.arange(len(mc))
    ds = np.arange(1, int(n**.5) + 1, 2)
    indices = []
    for d in ds:
        k = pos[d::2*d]
        indices.append(k[k >= 0])
    ptr = np.r_[0, np.cumsum(list(map(len, indices)))]
    mat = sparse.csr_matrix((np.ones(ptr[-1]), np.concatenate(indices), ptr),
                            shape=(len(ds), len(mc)))
    lam = s['lam'][mc]
    # Group by divisibility pattern AND sign. A hash only proposes the groups.
    key = np.random.default_rng(9).integers(1, 2**43, len(ds))
    h = np.asarray(mat.T @ key, np.int64) * lam
    _, ix, inv, freq = np.unique(h, return_index=True, return_inverse=True, return_counts=True)
    inv = inv.ravel()
    plain = mat[:, ix]
    assert (plain[:, inv] != mat).nnz == 0 and np.array_equal(lam[ix][inv], lam)
    twist = plain.multiply(lam[ix]).multiply(s['lam'][ds, None]).tocsr()
    primes = np.isin(ds, mp).astype(float)
    primes[0] = len(mp)
    mass = plain @ freq + primes
    center = np.r_[mass, twist @ freq + np.where(ds == 1, -primes, primes)]
    return (sparse.vstack([plain, twist], format='csr'), center, np.tile(np.sqrt(mass), 2),
            freq, inv, s['Om'][mc], len(mp))


def form(n, tau, th):
    # Equivalent scalings used on the large grid when IPM stalls on a face.
    if n == 4194304:
        if tau == .5 and th >= .25:
            return (128 if th in (.325,.35) else 1), False, 1
        if tau == 2 and th >= .375:
            # At .45 B*=90.4337. Nesting permits z<=1/91 at .475.
            return (128 if th >= .475 else 1), th == .45, (91 if th == .475 else 1)
    return 0, False, 1


def solve(a, b, rad, freq, inv, om, variant):
    # z=1/(1+t), y_g=z*sum_{m in g}(1+x_m), so 0<=y_g<=freq_g.
    # Scale rows by their tolerances. The origin is always feasible.
    scale = np.maximum(1, rad)
    a1 = a.multiply((1/scale)[:, None])
    mat = sparse.hstack([sparse.vstack([a1, -a1]),
                         np.r_[-(b+rad)/scale, (b-rad)/scale][:, None]], format='csc')
    bounds = np.column_stack([np.zeros(len(freq)+1), np.r_[freq, 1]])
    opts = dict(ipm_optimality_tolerance=1e-10)
    stretch, normalize, divisor = variant
    if not stretch:
        r = linprog(np.r_[np.zeros(len(freq)), -1.], A_ub=mat, b_ub=np.zeros(mat.shape[0]),
                    bounds=bounds, method='highs-ipm', options=opts)
    else:
        # Substitute u=stretch*z and s=Ay-(b-rad)*z. Give s its own
        # interval 0<=s<=2*rad*z instead of repeating the full matrix.
        h = len(b)
        x = mat[:h,:-1]
        if normalize:
            x = x.multiply(freq)
            bounds[:-1,1] = 1
        lower = mat[h:,-1:]
        width = lower+mat[:h,-1:]
        eq = sparse.hstack([x,-sparse.eye(h),-lower],format='csc')
        ub = sparse.hstack([sparse.csr_matrix(x.shape),sparse.eye(h),width],format='csc')
        eq[:,-1:] = eq[:,-1:]/stretch
        ub[:,-1:] = ub[:,-1:]/stretch
        bounds = np.vstack([bounds[:-1],np.tile([0,np.inf],(h,1)),[0,stretch]])
        bounds[-1,1] /= divisor
        r = linprog(np.r_[np.zeros(eq.shape[1]-1),-1024.],
                    A_eq=eq,b_eq=np.zeros(h),A_ub=ub,b_ub=np.zeros(h),bounds=bounds,
                    method='highs-ipm',options=dict(opts,presolve=False))
    if not r.success:
        raise RuntimeError(r.message)
    z = r.x[-1]/max(1,stretch)
    if z == 0:
        return dict(Bstar=None)
    y = r.x[:len(freq)]*(freq if normalize else 1)/z
    assert np.max(np.abs(a @ y - b) - rad) < 1e-4
    x = (y/freq)[inv] - 1.
    return dict(Bstar=round(1/z-1, 4),
                mass_by_Omega={k:round(float(x[om == k].sum()), 1) for k in range(2, 7)})


def run(n, taus):
    a, b, rad, freq, inv, om, p = assemble(n)
    print(n, len(om), '->', len(freq), file=sys.stderr, flush=True)
    for tau in taus:
        last = None
        for th in GRID:
            rows = a.shape[0]//2 + ((int(n**th)+1)//2 if th else 0)
            start = time.monotonic()
            if last != rows and (last is None or solution['Bstar'] is not None):
                solution = solve(a[:rows], b[:rows], rad[:rows]*tau, freq, inv, om, form(n,tau,th))
            # Increasing the cutoff only adds rows. Infeasibility persists.
            last = rows
            row = dict(N=n, tau=tau, th2=float(th), rows=rows, cols=len(om), P=p, **solution)
            print(json.dumps(row), flush=True)
            print(n, tau, th, solution['Bstar'], round(time.monotonic()-start, 2),
                  file=sys.stderr, flush=True)


if __name__ == '__main__':
    run(int(sys.argv[1]), list(map(float, sys.argv[2:])) or [1., .5, 2.])
