"""On new inputs remove both rough (unexposed) parts of the semiprime credit."""
from pairs import D, json, np, row, short, sieve


def test(n,omega,mu):
    r = int(n**.45)
    assert r**20 <= n**9 < (r+1)**20 and 4*r < n
    lo = n//4+1
    hi = n-lo+1
    # At small N the lower edge may lie below R^2. Retain the full divisor
    # sum there, including both divisors of a semiprime if both are small.
    a, rough = short(n,r,mu)
    out = dict(N=n,R=r)
    k = omega.copy()
    for label in ('real','rotated'):
        if label == 'rotated':
            for start in range(n//2+1,n//2+31):
                ix = slice(start,hi,30)
                for arr in (a,k,rough):
                    arr[ix] = np.roll(arr[ix],1)
        base = row(a,k,lo,hi,r)
        t = base['per_site']
        # Independent scalar test on the same two ends, without the diagonal shortcut.
        ix = slice(lo,hi)
        allowed = (k[ix] == 2) & ~rough[ix]
        pos = np.where(allowed,a[ix],0.)
        credit = (pos*pos[::-1]).mean()
        b = np.where(k[ix]>1,a[ix],0.)
        debit = 2*(np.maximum(b,0.)*np.maximum(-b[::-1],0.)).mean()
        visible_margin = credit-debit-t['threshold']
        assert abs(debit-t['opposite']) < 1e-8 and visible_margin <= t['margin']+1.e-8
        out[label]=dict(**t,visible22=round(float(credit),10),
                        visible_margin=round(float(visible_margin),10),pairs=base['pairs'])
    return out


if __name__ == '__main__':
    assert __debug__
    targets=json.loads((D/'visible-plan.json').read_text())['N']
    omega,mu=sieve(max(targets))
    print(json.dumps([test(n,omega,mu) for n in targets],indent=1))
