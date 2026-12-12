"""Reduce central.cpp counts, run the unrestricted quarter-root FFT, emit job 41."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy import fft

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'x/rev/pred'))
import lib


def quarter(lo, hi):
    # Each wheel is constant until q^4. Odd i,j address N/2-1 in the product.
    s = lib.sieve(hi)
    rows = np.empty(((hi-lo)//2, 2), np.int32)
    start = lo
    for q in map(int, s['primes']):
        if start >= hi:
            break
        end = min(hi, q**4+1)
        if end <= start:
            continue
        print('M,L', start, end, q, file=sys.stderr, flush=True)
        odd = slice(1, end, 2)
        ok = s['mf'][odd] >= q
        ok[0] = False
        length = fft.next_fast_len(end-1, real=True)
        p = fft.rfft(s['isp'][odd].astype(float), length)
        for j, v in enumerate([ok, ok*s['lam'][odd]]):
            a = fft.rfft(v.astype(float), length)
            a *= p
            w = fft.irfft(a, length)[start//2-1:end//2-1]
            assert np.max(np.abs(w-np.rint(w))) < 1e-4
            rows[(start-lo)//2:(end-lo)//2, j] = np.rint(w)
            del a, w
        del p
        start = end
    return rows


def summarize(lo, num, m, offset=0.):
    r = np.full(len(num), np.inf)
    valid = m > 0
    np.divide(num, m, out=r, where=valid)
    r += offset
    i = int(r.argmin())
    bad = np.flatnonzero(r<=0)
    return [int(valid.sum()), len(bad), round(float(r[i]), 5) if valid.any() else 9.,
            lo+2*i if valid.any() else None, (lo+2*bad[:50]).tolist()]


def reduce(lo, hi, c, q):
    c1, c2, c3, c4 = c.T
    m = c.sum(axis=1)
    mass, sign = q.T
    res = dict(O=summarize(lo, -sign, mass),
               rfb_L=summarize(lo, c1-c2+c3-c4, m, 1-2*.4-.02),
               layer=summarize(lo, .5*c1-.0625*c4, m),
               rfb_c3=summarize(lo, -c3, m, .4))
    return dict(mode='dense', lo=lo, hi=hi, k=1, res=res)


if __name__ == '__main__':
    lo, hi = map(int, sys.argv[1:3])
    assert 4 <= lo < hi and not (lo%2 or hi%2)
    c = np.fromfile(sys.argv[3], np.int32).reshape((hi-lo)//2, 4)
    q = quarter(lo, hi)
    if len(sys.argv)>4:
        q.tofile(sys.argv[4])
    print(json.dumps(reduce(lo, hi, c, q)))
