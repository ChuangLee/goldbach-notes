#!/usr/bin/env python3
"""Independent direct checks for the exact-scan arrays and summary statistics."""
import argparse
import csv
import json
from math import isqrt
from pathlib import Path

import numpy as np


def multiplicative_sigma(limit):
    spf = np.arange(limit+1, dtype=np.int64)
    for p in range(2, isqrt(limit)+1):
        if spf[p] == p:
            block = spf[p*p::p]
            np.minimum(block, p, out=block)
    sigma = np.ones(limit+1, dtype=np.int64)
    for n in range(2, limit+1):
        p = int(spf[n]); k = n//p; power = p
        while k % p == 0:
            power *= p; k //= p
        sigma[n] = sigma[k] * ((power*p-1)//(p-1))
    return sigma, spf


def quantiles(seq):
    return [float(v) for v in np.quantile(seq, [0, .1, .5, .9, .99, 1], method='inverted_cdf')]


def verify(dest):
    with np.load(dest/'targets.npz') as data:
        x = dict(data)
    with np.load(dest/'lower-tail.npz') as data:
        tail = data['counts']
    with np.load(dest/'coupling.npz') as data:
        cp = dict(data)
    n = x['N']; limit = int(n[-1]); nrows = len(n)
    sigma, spf = multiplicative_sigma(limit)
    idx = np.arange(limit+1); e = sigma-idx-1
    isp = (idx == spf) & (idx >= 2)
    small = np.arange(4, min(limit, 2000)+1, 2)
    rng = np.random.default_rng(14017)
    selected = np.unique(np.r_[small, n[rng.choice(nrows, min(32,nrows), replace=False)], limit,
                               n[np.argmax(x['least_positive'])]])
    for target in selected:
        j = target//2-2
        a = np.arange(2, target-1)
        u = e[a]+e[target-a]
        ordered = int((u==0).sum()); g = int(((u==0) & (2*a<=target)).sum())
        assert ordered == x['R'][j] and g == x['g'][j]
        assert np.array_equal(np.bincount(u[u<=len(tail)], minlength=len(tail)+1)[1:],tail[:,j])
        pos = u[u>0]; assert (pos.min() if pos.size else -1) == x['least_positive'][j]
        assert np.count_nonzero(u%2) == x['odd_energy'][j]
        for sector in ('all','odd'):
            mask = np.ones(len(a), dtype=bool) if sector=='all' else a%2==1
            v = u[mask]; first = v.sum(); second = (v*v).sum()
            assert first == x[sector+'_M1'][j] and second == x[sector+'_M2'][j]
            k = np.minimum(a[mask],target-a[mask]); roots = np.ceil(np.sqrt(k)).astype(np.int64)
            assert first-roots.sum() == x[sector+'_gap1'][j]
            assert second-(roots*roots).sum() == x[sector+'_gap2'][j]
            if sector=='odd':
                mask &= 2*a != target
            delta = e[a[mask]]-e[target-a[mask]]
            assert (delta*delta).sum()//2 == cp[sector+'_D'][j]
            values = np.sort(e[a[mask]]); z = np.count_nonzero(values==0)
            cost = (values[z:2*z]**2).sum() if 2*z<=len(values) else -1
            assert cost == cp[sector+'_T'][j]
    # Verify an arithmetic comparison independently of the sigma sieve for every N.
    e1 = Path(__file__).resolve().parents[1]/'E1-structure-residual'/'counts.u32'
    compared = False
    if e1.exists():
        assert np.array_equal(np.memmap(e1, dtype='<u4', mode='r')[n//2], x['R'])
        compared = True
    assert np.array_equal(x['g'],(x['R']+isp[n//2])//2)
    assert np.all(x['all_M2']%4 == x['odd_energy']%4)
    with (dest/'residues.csv').open() as f:
        for row in csv.DictReader(f):
            m,k,count,first = [int(row[t]) for t in ('modulus','residue','targets','first_N')]
            if k == 0:  # every proposed uniform nonzero residue must pass this row
                hits = n[x['g']%m == 0]
                assert len(hits)==count and (hits[0] if count else -1) == first
    out = {'direct_targets':len(selected), 'all_R_vs_E1':compared,
           'R_total':int(x['R'].sum()),'g_total':int(x['g'].sum()),
           'g_by_parity':np.bincount(x['g']%2,minlength=2).tolist(),
           'one_unordered':n[x['g']==1].tolist(),'one_ordered':n[x['R']==1].tolist(),
           'last':{k:int(v[-1]) for k,v in x.items()}, 'coupling_last':{k:int(v[-1]) for k,v in cp.items()}}
    second = x['least_positive']; good = second >= 0
    unique, counts = np.unique(second, return_counts=True)
    out.update(least_positive_freq=dict(zip(map(str,unique.tolist()), counts.tolist())),
               least_positive_quantiles=quantiles(second[good]), max_least_positive_targets=n[second==second.max()].tolist(),
               low_tail_quantiles={k:quantiles(x['R'] + tail[:k].sum(axis=0, dtype=np.int64)) for k in (0,3,8,16,32,64)},
               positive_tail_total={k:int(tail[:k].sum()) for k in (3,8,16,32,64)})
    for sector in ('all','odd'):
        domain = x[sector+'_triangle_domain'].astype(bool)
        ok = domain & (x[sector+'_triangle_upper']>0) & (x[sector+'_triangle_lower']>0)
        mass = n-3 if sector=='all' else n//2-2
        recent = n>=max(4,limit//2)
        available = cp[sector+'_T']>=0
        margin = cp[sector+'_D']-cp[sector+'_T']
        if sector=='odd':
            margin -= cp['odd_maxsq_bound']
        out[sector] = dict(triangle_failures=int((~ok).sum()),triangle_last_failure=int(n[~ok].max(initial=0)),
                linear_excludes=n[x[sector+'_gap1']<0].tolist(),square_excludes=n[x[sector+'_gap2']<0].tolist(),
                coupling_domain_fails=int((~available).sum()),coupling_negative=int(np.count_nonzero(available & (margin<0))),
                coupling_last_failure=int(n[(~available) | (margin<0)].max(initial=0)))
        if np.all(mass[recent]>0):
            for k in ('lower','upper'):
                out[sector]['triangle_'+k+'_quantiles_recent']=quantiles(x[sector+'_triangle_'+k][recent]/(mass[recent]*n[recent].astype(float)**2))
            out[sector]['gap1_over_bound_recent']=quantiles(x[sector+'_gap1'][recent]/(x[sector+'_M1'][recent]-x[sector+'_gap1'][recent]))
            out[sector]['coupling_margin_over_N3_recent']=quantiles(margin[recent]/n[recent].astype(float)**3)
    for name in ('all_floor1','all_floor2'):
        out[name+'_excludes']=n[good & (x[name]<0)].tolist()
    classes = {}
    for m in range(2,65):
        zero = n[x['g']%m == 0]
        classes[m]= dict(residues_seen=len(np.unique(x['g']%m)), coverage=len(np.unique(zero%120)), first=int(zero[0]) if zero.size else None, count=len(zero))
    out['zero_mod_m_classes_mod_120'] = classes
    (dest/'summary.json').write_text(json.dumps(out, indent=2)+'\n')
    print(f'{len(selected)} direct full target enumerations passed; {nrows} targets; external NTT comparison: {compared}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=Path(__file__).resolve().parent)
    verify(parser.parse_args().out)
