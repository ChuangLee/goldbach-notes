"""Ordered central reflections. Run with Python 3 and NumPy, stdout is JSON."""
from pathlib import Path
from math import isqrt, log, prod
import json
import numpy as np

ROOT = Path(__file__).resolve().parent
PLAN = json.loads((ROOT/'plan.json').read_text())


def build(m):
    # Number of distinct factors and the squarefree flag, both from the integers.
    k = np.zeros(m+1, np.int8)
    sf = np.ones(m+1, bool)
    for p in range(2,m+1):
        if not k[p]:
            k[p::p] += 1
            if p*p <= m:
                sf[p*p::p*p] = False
    logn = np.log(np.maximum(1,np.arange(m+1)))
    b = logn/2
    for d in range(2,isqrt(m)+1):
        if sf[d]:
            ix = slice(d*d+d,None,d)
            b[ix] += (-1 if k[d]%2 else 1) * (logn[ix]*.5-log(d))
    # Independent exact check: exp(2B) is the ratio of two integers.
    for n in range(2,min(m,4096)+1):
        t, num, den, factors = n, 1, 1, []
        for p in range(2,isqrt(n)+1):
            while t%p==0:
                factors.append(p)
                t //= p
        if t>1:
            factors.append(t)
        primes = sorted(set(factors))
        assert k[n]==len(primes) and sf[n]==(len(primes)==len(factors))
        for mask in range(1<<len(primes)):
            d = prod(p for j,p in enumerate(primes) if (mask>>j)&1)
            if d*d<n:
                if bin(mask).count('1')%2:
                    den *= n
                    num *= d*d
                else:
                    num *= n
                    den *= d*d
        assert abs(2*b[n]-log(num/den))<1e-11
    assert abs(b[8]-log(2)) < 1e-12 and not sf[8]
    sf[:2] = False
    b[~sf] = 0.
    layer = np.where(sf,k,0)
    odd = (layer>1) & (layer%2==1)
    err = float(np.abs(b[odd]).max())
    assert err<1e-9 and np.max(b[layer==4])<1e-9 and np.min(b[layer==2])>0
    b[odd] = 0.
    b[abs(b)<1.e-10] = 0.
    neg = np.nonzero(b < 0)[0]
    tag = np.nonzero((layer==2) & (np.arange(m+1)%2==neg[0]%2))[0]
    for i in tag:
        if neg[0]/3 < i < neg[0]*3:
            edge=[int(i),int(neg[0]),float(b[i]),float(b[neg[0]])]
            break
    return b, layer, logn, dict(checked_through=4096,odd_error=err,
                                without_squarefree_at_8=log(2),opposite_edge=edge)


def summary(x,y,lx,ly,logs,tags,mid):
    # First score even composites only. Two directions, one copy at the center.
    left = np.where(lx%2==0,x,0.)
    right = np.where(ly%2==0,y,0.)
    v = 2*(left*right)
    center = mid[0]**2 if mid[1]%2==0 else 0.
    dd = v[(lx==2)&(ly==2)].sum() + (center if mid[1]==2 else 0.)
    positive, debit = v[v>0].sum()+center, -v[v<0].sum()
    cc = positive-debit
    # Then audit with single-end readings and finally with the prime pair count.
    h = np.where(lx==1,logs,0.)
    j = np.where(ly==1,tags,0.)
    diag = mid[2] if mid[1]==1 else 0.
    bb = 2*(x*y).sum()+mid[0]**2
    bp = (x*j+y*h).sum()+mid[0]*diag
    g = 2*(h*j).sum()+diag**2
    assert abs(cc+bp-bb-g/4)<1e-7*len(x)
    assert dd-debit<=cc+1e-7*len(x)
    return dict(C=cc,D=dd,positive=positive,debit=debit,restricted=dd-debit,
                BB=bb,BP=bp,threshold=bb-bp,exact=cc+bp-bb,G=g,
                pair_count=int(2*np.count_nonzero((lx==1)&(ly==1))+(mid[1]==1)))


def least(x,y,lx,ly,center,layered):
    a = np.where(lx%2==0,x,0.)
    b = np.where(ly%2==0,y,0.)
    value = center
    for i in range(30):
        l,r = a[i::30],b[i::30]
        if layered:
            k = ly[i::30]
            for j in np.unique(k):
                if j and j%2==0:
                    mask = k==j
                    value += 2*(np.sort(l[mask])*np.sort(r[mask])[::-1]).sum()
        else:
            value += 2*(np.sort(l)*np.sort(r)[::-1]).sum()
    return value


def measure(n,b,layer,logs):
    lo = n//4+1
    m = n//2
    lower,upper = slice(lo,m),slice(n-lo,m,-1)
    mid = b[m],layer[m],logs[m]
    x,y = b[lower],b[upper]
    a,c = layer[lower],layer[upper]
    l,r = logs[lower],logs[upper]
    z = mid[0]**2 if mid[1]%2==0 else 0.
    out = dict(N=n,sites=2*len(x)+1)
    out['real'] = summary(x,y,a,c,l,r,mid)
    order = np.arange(len(x))
    for i in range(30):
        order[i::30]=np.roll(order[i::30],-1)
    out['rolled'] = summary(x,y[order],a,c[order],l,r[order],mid)
    floor = least(x,y,a,c,z,False)
    levels = least(x,y,a,c,z,True)
    assert floor<=min(levels,out['rolled']['C'])+1e-6
    assert levels<=out['real']['C']+1e-6
    for key in ('real','rolled'):
        for name in out[key]:
            if name!='pair_count':
                out[key][name]=round(float(out[key][name])/out['sites'],10)
    out['min_mod30']=round(float(floor)/out['sites'],10)
    out['min_mod30_fix_layer']=round(float(levels)/out['sites'],10)
    return out


if __name__=='__main__':
    assert __debug__
    groups = {k:PLAN[k] for k in ('reference','transfer')}
    groups['fresh'] = [2**22+30*i+2*(i%7)+6 for i in range(16)]
    b,k,l,checks = build(max(max(a) for a in groups.values()))
    data={name:[measure(n,b,k,l) for n in ns] for name,ns in groups.items()}
    print(json.dumps(dict(checks=checks,**data),indent=1))
