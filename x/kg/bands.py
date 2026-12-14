"""Endpoint-local colourings of the same X29 addresses. Only used for panel programs."""
from dataclasses import dataclass
import numpy as np
from panels import H


def counts(key,mask,size):
    return np.bincount(key[mask],minlength=size)


def report(m,l,r):
    d = m-l-r
    return dict(mode='margins',m=m.tolist(),row=d.sum(axis=1).tolist(),col=d.sum(axis=0).tolist())


@dataclass
class Trial:
    d: int
    start: int
    cells: object
    flags: object
    actual: object
    left: object
    right: object
    original: object
    strata: object

    def grid(self):
        k,d = self.cells,self.d
        m = np.bincount(k,minlength=d*d)
        l = counts(k,self.left==1,d*d)
        r = counts(k,self.right==1,d*d)
        return [a.reshape(d,d) for a in (m,l,r)]

    def reports(self):
        return [(0,report(*self.grid()))]

    def audit(self):
        """Side channel for controls. Never exposed to the margin-only optimizer."""
        n = self.start
        l,r = self.left,self.right
        k = self.flags[n:]
        m0 = np.bincount(k,minlength=4)
        l0 = counts(k,l[n:]==1,4)
        r0 = counts(k,r[n:]==1,4)
        m,x,y = self.grid()
        pp = l*r
        u = l0+r0-m0
        chosen = (k==0)
        by_band = self.cells[n:][chosen]%self.d
        def band(mask):
            return counts(by_band,mask,self.d-1)
        deficit = band(l[n:][chosen]==1)+band(r[n:][chosen]==1)-np.bincount(by_band,minlength=self.d-1)
        # Evaluate the fixed descending potentials on the reserved addresses only.
        w = self.cells[:n]%self.d-self.cells[:n]//self.d
        penalty = np.maximum(0,np.maximum(w,-1-w))-w*(1-l[:n]-r[:n])
        side = report(*(v.reshape(2,2) for v in (m0,l0,r0)))
        return dict(single=max(0,int((x+y-m).max())),cell=(x+y-m).tolist(),
                    truth=int(pp.sum()),bad=int(r[self.actual].sum()),
                    moved=int((r!=self.original).sum()),band=deficit.tolist(),
                    pooled=int(u[0]),collapsed=side,reserve_pairs=int(pp[:n].sum()),
                    reserve_loss=int(penalty.sum()),rows=len(l),minimum=int(m.min()))


def make(source,rows,d,b,bound,lag,world):
    """Only the controller sees actual right factor flags when lag is nonzero."""
    x,n = rows.x,rows.n
    start = d*d*b
    if not 2<=d<=16 or b<1 or start>=len(x):
        raise ValueError('not enough addresses or bad band dimensions')
    if lag:
        if (lag*H<=x[-1]-x[0] or n-x[0]+lag*H>=len(source.factor)
                or x[-1]+lag*H>=n-x[-1]):
            raise ValueError('shift overlaps the centers or exceeds sieve range')
        a = source.factor[x+lag*H]<=bound
        z = source.factor[n-x+lag*H]<=bound
    else:
        a,z = rows.left_small<=bound,rows.right_small<=bound
    actual = rows.right_small<=bound
    rank = np.arange(len(x))
    k = (rank-start)%(d-1)
    # Each endpoint needs its own flag and the public address order only.
    i = np.where(rank<start,rank//d%d,k+1-a)
    j = np.where(rank<start,rank%d,k+z)
    cells = i*d+j
    strata = 4*j+2*z+actual
    l,r = rows.left,rows.right
    if world=='real':
        target = r
    elif world=='global':
        target = np.roll(r,1)
    elif world=='right':
        order = np.argsort(strata,kind='stable')
        sorted_tags = strata[order]
        first = np.flatnonzero(np.r_[True,sorted_tags[1:]!=sorted_tags[:-1]])
        prev = np.arange(-1,len(r)-1)
        prev[first] = np.r_[first[1:]-1,len(r)-1]
        target = np.empty_like(r)
        target[order] = r[order[prev]]
    elif world=='avoid':
        group = 4*cells+2*z+actual
        order = np.argsort(2*group+l,kind='stable')
        size = np.bincount(group)
        take = counts(group,r==1,len(size))
        index = np.arange(len(r))-(size.cumsum()-size)[group[order]]
        target = np.empty_like(r)
        target[order] = index<take[group[order]]
    else:
        raise ValueError('unknown band world')
    return Trial(d,start,cells,2*a+z,actual,l,target,r,strata)
