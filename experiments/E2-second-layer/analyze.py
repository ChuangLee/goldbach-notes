"""Recompute the fits and all dyadic and modular statistics."""
import csv
import hashlib
import importlib.util
import json
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
E1 = HERE.parent / 'E1-structure-residual'
X = 100_000_000
STOP = X // 2 + 1
START_HIGH = 25_000_000
BLOCK = 500_000


def write_csv(name, rows):
    with open(HERE / name, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def e1_model():
    # E1 opens counts.u32 at import, relative to cwd.
    spec = importlib.util.spec_from_file_location('e1_model', E1 / 'analyze.py')
    module = importlib.util.module_from_spec(spec)
    sys.dont_write_bytecode = True
    prev = Path.cwd()
    try:
        os.chdir(E1)
        spec.loader.exec_module(module)
    finally:
        os.chdir(prev)
    return module


def load(name, dtype):
    return np.memmap(HERE / name, mode='r', shape=(STOP,), dtype=dtype)


def build_hl(model, squares):
    spline, quality = model.integral_spline()
    hl = np.memmap(HERE / '.hl.f64', mode='w+', dtype='<f8', shape=(STOP,))
    hl[:3] = np.nan
    cross = norm = 0.
    for lo in range(3, STOP, BLOCK):
        hi = min(lo + BLOCK, STOP)
        i = np.arange(lo, hi)
        n = 2*i
        h = n*spline(np.log(n))*model.singular(i)[0]
        hl[lo:hi] = h
        t = squares[lo:hi].astype(float)
        cross += np.sum((model.COUNTS[lo:hi]-h)*t/h)
        norm += np.sum(t*t/h)
    hl.flush()
    return hl, -cross/norm, quality


def summarize(model, hl, squares, prime_power, c):
    dyadic, groups, variances = [], [], []
    # Each row contains count, sum and squared sum per residue class.
    all_groups = {}
    window = np.memmap(HERE / 'delta2-high.f64', mode='w+', dtype='<f8',
                       shape=(STOP-START_HIGH,))
    comparison = {}
    for k in range(2, X.bit_length()):
        first, end = max(3, 2**(k-1)), min(STOP, 2**k)
        moments = np.zeros((3, 2))
        variance_sums = np.zeros(8)
        cross = norm = 0.
        for lo in range(first, end, BLOCK):
            hi = min(end, lo+BLOCK)
            # Split at the inclusive high-window boundary.
            cuts = [lo, START_HIGH, hi] if lo < START_HIGH < hi else [lo, hi]
            for a,b in zip(cuts, cuts[1:]):
                n = 2*np.arange(a,b)
                h = hl[a:b]
                d = model.COUNTS[a:b] - h
                u = squares[a:b].astype(float)
                rt = np.sqrt(h)
                logn = np.log(n)
                cross += np.sum(d*u/h)
                norm += np.sum(u*u/h)
                scopes = [f'k{k}', 'all']
                if a >= START_HIGH:
                    scopes.append('high')
                for j, (label, coef) in enumerate([('0', 0.), ('1', 1.), ('fit', c)]):
                    v = (d + coef*u)/rt
                    v2 = v*v
                    moments[j] += (v.sum(), v2.sum())
                    for p in (3,5,7):
                        # Residues in a consecutive run of even N cycle every p.
                        block = np.array([(len(v[r::p]), v[r::p].sum(), v2[r::p].sum())
                                          for r in range(p)])
                        order = (n[0] + 2*np.arange(p)) % p
                        for scope in scopes:
                            key = (scope,label,p)
                            if key not in all_groups:
                                all_groups[key] = np.zeros((p,3))
                            all_groups[key][order] += block
                    if label == 'fit':
                        D = d+c*u
                        variance_sums += [D.sum(), D@D, h.sum(), h@logn,
                                          np.sum(h/logn), logn.sum(),
                                          np.sum(v2/logn), np.sum(v/np.sqrt(logn))]
                        if a >= START_HIGH:
                            window[a-START_HIGH:b-START_HIGH] = v
                for scope in scopes[1:]:
                    record = comparison.setdefault(scope, np.zeros(7))
                    extra = (d+2*prime_power[a:b])/rt
                    record += [len(u), u.sum(), prime_power[a:b].sum(), extra.sum(),
                               extra@extra, np.sum(d*u/h), np.sum(u*u/h)]
        size = end-first
        for label,(s,ss) in zip(('0','1','fit'), moments):
            mu = s/size
            dyadic.append(dict(k=k, first=2*first,last=2*end-2,count=size,
                               c=label,mean=mu,sd=np.sqrt(max(0,ss/size-mu*mu)),
                               local_fit=-cross/norm if norm else ''))
        m,ms,h,hlog,hdiv,ln,vlog2,vlog = variance_sums/size
        raw = max(0,ms-m*m)
        variances.append(dict(k=k,count=size,mean_log=ln,raw_var=raw,mean_H=h,
                              var_over_H=raw/h,var_over_H_log=raw/hlog,
                              var_over_H_div_log=raw/hdiv,
                              pointwise_var=dyadic[-1]['sd']**2,
                              pointwise_var_over_log=max(0,vlog2-vlog*vlog)))
    for (scope,label,p), arr in all_groups.items():
        cnt,s,ss = arr.T
        mu = s.sum()/cnt.sum()
        present = cnt>0
        means = s[present]/cnt[present]
        total = ss.sum()-s.sum()*mu
        eta = np.sum(cnt[present]*(means-mu)**2)/total if total>0 and cnt.sum()>1 else ''
        for r,m in zip(np.flatnonzero(present),means):
            groups.append(dict(scope=scope,c=label,p=p,r=r,count=int(cnt[r]),
                               mean=m,eta2=eta,overall=mu,
                               sd=np.sqrt(max(0,total/cnt.sum()))))
    window.flush()
    write_csv('dyadic.csv',dyadic)
    write_csv('groups.csv',groups)
    write_csv('variance.csv',variances)
    rows = []
    for scope,(num,s,t,v,vv,dt,tt) in comparison.items():
        rows.append(dict(scope=scope,count=int(num),mean_T=s/num,mean_Tprime=t/num,
                         mean_delta_allpowers=v/num,sd_delta_allpowers=np.sqrt(vv/num-(v/num)**2),
                         local_fit=-dt/tt))
    write_csv('powers_comparison.csv',rows)


if __name__ == '__main__':
    os.chdir(HERE)
    with open(E1 / 'counts.u32', 'rb') as f:
        sha = hashlib.file_digest(f, 'sha256').hexdigest()
    assert sha == (E1/'counts.sha256').read_text().split()[0]
    model = e1_model()
    assert model.X == X
    squares = load('T.u16','<u2')
    hl,c,quality = build_hl(model,squares)
    print(f'global c = {c:.12f}',flush=True)
    summarize(model,hl,squares,load('Tprime.f64','<f8'),c)
    (HERE/'fit.json').write_text(json.dumps(dict(c=c, input_sha256=sha, quadrature=quality),
                                             indent=2)+'\n')
    del hl
    (HERE/'.hl.f64').unlink()
