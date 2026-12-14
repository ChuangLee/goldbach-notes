"""Arithmetic input for the finite table language. Loaded only for panel programs."""
from dataclasses import dataclass
import hashlib
from math import isqrt

try:
    import numpy as np
except ImportError as exc:
    raise ValueError('panel programs require NumPy') from exc

H = 30030


class Source:
    def __init__(self,end):
        if type(end)!=int or not 2**23<=end<=2**27:
            raise ValueError('outside the supported finite panel range')
        self.p = np.ones(end+1,dtype=np.int8)
        self.p[:2] = 0
        for i in range(2,isqrt(end)+1):
            if self.p[i]:
                self.p[i*i::i] = 0
        self.factor = np.full(end+1,4096,dtype=np.uint16)
        for i in range(4095,1,-1):
            if self.p[i]:
                self.factor[2*i::i] = i
        self.current = None

    def rows(self,n):
        if n>=len(self.p):
            raise ValueError('panel not covered by sieve')
        if self.current is None or n!=self.current.n:
            lo = n//4
            x = np.arange(lo+(lo%2==0),lo+n//32-4*H,2)
            x = x[(np.gcd(x,H)==1)&(np.gcd(n-x,H)==1)]
            self.current = Rows(n,x,self.factor[x],self.factor[n-x],self.p[x],self.p[n-x])
        return self.current


@dataclass
class Rows:
    n: int
    x: object
    left_small: object
    right_small: object
    left: object
    right: object

    def __post_init__(self):
        h = hashlib.sha256(str(self.n).encode()+b'/')
        for a in (self.x,self.left_small,self.right_small,self.left,self.right):
            h.update(a.astype(a.dtype.newbyteorder('<'),copy=False).tobytes())
        self.fingerprint = h.hexdigest()

    def group(self,count):
        return Groups(count,(self.x//2)%count,self)


@dataclass
class Groups:
    count: int
    ids: object
    rows: Rows

    def mark(self,left,right):
        a = self.rows.left_small<=left
        b = self.rows.right_small<=right
        return Marked(self.count,4*self.ids+2*a+b,self.rows.left,self.rows.right,self.rows.x)


@dataclass
class Marked:
    count: int
    key: object
    left: object
    right: object
    x: object
    hidden: object = None

    def flip(self,d):
        # Expose a coarser description to the reports. Only the controller
        # still knows which right endpoints were certified composite.
        hidden = self.key%2 if self.hidden is None else self.hidden
        key = self.key ^ ((self.x//2)%8<d)
        return Marked(self.count,key,self.left,self.right,self.x,hidden)

    def rotate(self,world):
        key,l,r = self.key,self.left,self.right
        if world=='real':
            z = r
        elif world=='global':
            z = np.roll(r,1)
        elif world=='right':
            # Rotate within (public group, right mark). The right mark stays valid.
            b = 2*(key//4)+(key%2)
            if self.hidden is not None:
                b = 2*b+self.hidden
            order = np.argsort(b,kind='stable')
            ends = np.cumsum(np.bincount(b[order]))
            starts = np.r_[0,ends[:-1]]
            nonempty = starts<ends
            prev = np.arange(-1,len(order)-1)
            prev[starts[nonempty]] = ends[nonempty]-1
            z = np.empty_like(r)
            z[order] = r[order[prev]]
        elif world=='avoid':
            # Fill non-left-prime rows first, separately in each joint cell.
            cells = key if self.hidden is None else 2*key+self.hidden
            order = np.argsort(2*cells+l,kind='stable')
            size = np.bincount(cells)
            take = np.bincount(cells[r==1],minlength=len(size))
            local = np.arange(len(l))-(size.cumsum()-size)[cells[order]]
            z = np.empty_like(r)
            z[order] = local<take[cells[order]]
        else:
            raise ValueError('invalid control')
        return Marked(self.count,key,l,z,self.x,self.hidden)

    def reports(self):
        key,l,r = self.key,self.left,self.right
        def total(labels):
            def count(x):
                return np.bincount(x,minlength=2*self.count).reshape(-1,2)
            return (count(labels)-count(labels[l==1])-count(labels[r==1])).tolist()
        row = total(key//2)
        col = total(2*(key//4)+key%2)
        m = np.bincount(key,minlength=4*self.count).reshape(-1,2,2).tolist()
        return [(i,dict(mode='margins',m=m[i],row=row[i],col=col[i])) for i in range(self.count)]
