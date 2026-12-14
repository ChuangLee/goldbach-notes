"""Audit M66 translations, independent of the choice of a winning mask."""
from itertools import product
from pathlib import Path
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/'x/kg'))
import layers
import panels
import sectors


def read(name):
    return json.loads((HERE/(name+'.json')).read_text())


def dynamic(spec):
    """Ford-Fulkerson static objective by enumeration, without the layer graph."""
    m = spec['m']
    nr, nc = len(m), len(m[0])
    opt = {}
    for d in product(*(range(-x, x+1) for row in m for x in row)):
        r = tuple(sum(d[i:i+nc]) for i in range(0,len(d),nc))
        c = tuple(sum(d[j::nc]) for j in range(nc))
        if min(r+c) >= 0:
            cost = sum(max(-x,0) for x in d)
            opt[r+c] = min(cost,opt.get(r+c,cost))
    assert len(opt)==spec['reports']
    keys = list(opt)
    grid = tuple(1+max(t) for t in zip(*keys))
    index = tuple(np.array(keys).T)
    rate = np.array([sum(k[:nr]) for k in keys])
    # Zero flow is admissible under every upper bound. Prefix maxima allow
    # unused supply/demand independently in every row and column.
    costs = np.array(list(opt.values()))
    checks = []
    for h in range(1,min(nr,nc)+1):  # one level beyond the predicted plateau
        f = np.zeros(grid,dtype=np.int64)
        f[index] = h*rate-costs
        for axis in range(f.ndim):
            np.maximum.accumulate(f,axis=axis,out=f)
        checks.append((h*rate-f[index]).tolist())
    for key,profile in zip(keys,zip(*checks)):
        p = dict(mode='margins',m=m,row=list(key[:nr]),col=list(key[nr:]))
        v = layers.solve(p)['verified']
        curve = v['curve'][1:]
        assert list(profile)==curve+[v['value']]*(len(profile)-len(curve))
        assert profile[-2]==profile[-1]==opt[key]
    return dict(tables=len(keys),heights=len(checks),values=len(keys)*len(checks))


def recoding(source):
    # Conditional Frechet lower bound on every atom with both bits unmarked.
    bounds = read('frozen')['bounds']
    checks = exact = total = 0
    for row in read('comparison')['data']['real']:
        n = row['n']
        t = sectors.flags(source.rows(n),bounds,'real')
        u = []
        for i in range(len(bounds)):
            at = t.key==4*i
            u.append(int(t.left[at].sum()+t.right[at].sum()-at.sum()))
        ceiling = sum(max(z,0) for z in u)
        assert u==row['deficits'] and ceiling==row['adaptive']
        reports = t.reports()
        for mask in product('01',repeat=len(bounds)):
            visible = sum(x for x,b in zip(u,mask) if b=='1')
            result = sectors.binary(reports,''.join(mask))
            value = layers.solve(result['merged'])['verified']['value']
            assert value==max(0,visible)<=ceiling
            exact += value==ceiling
            checks += 1
        assert sectors.binary(reports,'auto')['value']==ceiling
        total += ceiling
    return dict(masks=checks,attainers=exact,ceiling=total)


def buchstab(source,old):
    """On right-prime rows, remove x divisible by p in increasing order."""
    n = old['N']
    x = source.rows(n).x[2::4]   # third public class, bound 127
    y = n-x
    primes = [p for p in range(17,128) if source.p[p]]
    assert min(x.min(),y.min())>127
    assert (np.gcd(x,panels.H)==1).all() and (np.gcd(y,panels.H)==1).all()
    # Rebuild the right control by residue tests, without the stored factor table.
    free = np.ones(len(y),dtype=bool)
    for p in primes:
        free &= y%p!=0
    left = source.p[x].astype(bool)
    real = source.p[y].astype(bool)
    assert not real[~free].any()
    shifted = real.copy()
    shifted[free] = np.roll(real[free],1)
    alive = np.ones(len(x),dtype=bool)
    terms = []
    for p in primes:
        hit = alive & (y%p==n%p)
        assert not left[hit].any()
        a,b = int(real[hit].sum()),int(shifted[hit].sum())
        if n%p==0:
            assert a==0
        terms.append([p,a,b])
        alive &= ~hit
    h = [sum(t[j] for t in terms) for j in (1,2)]
    right = int(real.sum())
    cut = int(left[alive & free].sum())+right-int((alive & free).sum())
    assert h==[right-int(z[alive].sum()) for z in (real,shifted)]
    assert h==old['R10'] and cut==old['cut'] and right==old['R']
    assert [cut-v for v in h]==old['deficit']
    return dict(N=n,H=h,cut=cut,terms=terms)


def coverage():
    """Account for original claims explicitly. A citation count cannot do this."""
    base = HERE.parents[1]/'x/kg/surveys'
    def sheet(topic):
        return json.loads((base/('M66-'+topic+'.json')).read_text())
    claims = ['fact:M66-'+name+'.'+f['id']
              for name in ('depth','memory') for f in sheet(name)['facts']]
    claims += ['il:86cfb2','il:ad2bbc']
    facts = sheet('priority')['facts']
    index = {key:[f['id'] for f in facts if key in f['sources']] for key in claims}
    missing = [key for key,items in index.items() if not items]
    assert not missing, missing
    return index


def run():
    small = [dynamic(s) for s in read('exhaust')]
    examples = read('witness')
    source = panels.Source(max(r['N'] for r in examples))
    return dict(coverage=coverage(),dynamic=small,recoding=recoding(source),
                columns=['least_p','right_prime','rotated_label'],
                buchstab=[buchstab(source,r) for r in examples])


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('checks require assertions')
    print(json.dumps(run(),sort_keys=True,separators=(',',':')))
