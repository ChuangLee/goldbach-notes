"""Address construction for the typed language. Only the address and label operations need NumPy."""
from dataclasses import dataclass

import ladder


@dataclass
class Addresses:
    width: int
    index: object
    left_closed: object
    right_closed: object
    left: object
    right: object

    def rotate(self,world):
        import numpy as np
        d=self.width
        l,r=self.left,self.right
        if world=='real':
            z=r
        elif world=='right':
            # Stay inside every public right class and its actual hard flag.
            key=2*(self.index%d)+self.right_closed
            order=np.argsort(key,kind='stable')
            _,start,length=np.unique(key[order],return_index=True,return_counts=True)
            prev=np.arange(-1,len(order)-1)
            prev[start]=start+length-1
            z=np.empty_like(r)
            z[order]=r[order[prev]]
        elif world=='avoid':
            # Keep both flags, the full cell, the left vector, and each right count.
            key=4*self.index+2*self.left_closed+self.right_closed
            order=np.argsort(2*key+l,kind='stable')
            size=np.bincount(key,minlength=4*d*d)
            take=np.bincount(key[r==1],minlength=len(size))
            z=np.empty_like(r)
            z[order]=np.arange(len(l))-(size.cumsum()-size)[key[order]]<take[key[order]]
        else:
            raise ValueError('control must preserve hard flags')
        if np.any(l[self.left_closed]) or np.any(z[self.right_closed]):
            raise ValueError('prime label on a hard exclusion')
        return Addresses(d,self.index,self.left_closed,self.right_closed,l,z)

    def report(self):
        """No cell-level D or prime intersections pass to the solver."""
        import numpy as np
        i,d=self.index,self.width
        def count(a):
            return np.bincount(a,minlength=d*d).reshape(d,d).tolist()
        def margin(k):
            def hist(j):
                return np.bincount(j,minlength=d)
            return (hist(k)-hist(k[self.left==1])-hist(k[self.right==1])).tolist()
        return dict(m=count(i),row=margin(i//d),col=margin(i%d),
                    closed=count(i[self.left_closed & self.right_closed]),
                    open=count(i[~self.left_closed & ~self.right_closed]))

    def truth(self):
        """Experiment-only full cells, deliberately unavailable to the language."""
        import numpy as np
        i,d=self.index,self.width
        def count(mask):
            return np.bincount(i[mask],minlength=d*d).reshape(d,d)
        return (count(~(self.left_closed & self.right_closed))-
                count(self.left==1)-count(self.right==1)).tolist()

    def lift(self,x):
        """Realize a residual table with the minimum overlap, retaining every hard flag."""
        import numpy as np
        d=self.width
        a,b=self.left_closed,self.right_closed
        order=np.argsort(2*self.index+(a|b),kind='stable')
        i=self.index[order]
        width=np.bincount(i,minlength=d*d)
        k=np.arange(len(i))-(width.cumsum()-width)[i]
        available=~(a[order]&b[order])
        # Open rows precede singly marked rows. A closed pair is never assigned.
        # Count the rank among available rows, ignoring both-closed rows.
        skip=(~available).cumsum()
        starts=width.cumsum()-width
        rank=k-skip+np.r_[0,skip][starts[i]]
        active=np.bincount(i[available],minlength=d*d)
        v=np.asarray(x).reshape(-1)[i]
        both=available & (rank < -v)
        single=available & ~both & (rank < active[i]-np.maximum(v,0))
        left=np.zeros_like(self.left)
        right=np.zeros_like(self.right)
        left[order]=both|(single&~a[order])
        right[order]=both|(single&a[order])
        alt=Addresses(d,self.index,a,b,left,right).rotate('real')
        if alt.report()!=self.report() or alt.truth()!=x:
            raise ValueError('unrealizable witness')
        return alt


def build(rows,d,bound,period,pad,variant='ladder'):
    import numpy as np
    if not (3<=d<=12 and 13<=bound<=4095 and 0<=period<=65536 and pad>=0):
        raise ValueError('invalid address parameters')
    a,b=rows.left_small<=bound,rows.right_small<=bound
    if variant not in ('ladder','rankladder','opengrid'):
        raise ValueError('unknown address policy')
    z=rows.x//2 if variant=='ladder' else np.arange(len(rows.x))
    lo=z%(d-1)
    hi=lo+1
    if period:
        wrap=(z//(d-1))%period==0
        lo[wrap]=0
        hi[wrap]=d-1
    key=d*np.where(a,lo,hi)+np.where(b,hi,lo)
    if pad:
        donors=(~a&~b) if variant=='opengrid' else (a&b)
        take=np.flatnonzero(donors)[:pad*d*d]
        if len(take)<pad*d*d:
            raise ValueError('not enough addresses with the requested public flags')
        key[take]=np.arange(len(take))//pad
    return Addresses(d,key,a,b,rows.left,rows.right)


def audit(p):
    r,c,A,B=ladder.checked(p)
    cert=ladder.solve(p)
    result=dict(value=cert['value'],certificate=cert,
                raw_floor=min(map(min,p['m'])),active_floor=min(map(min,A)))
    if len(r)<=14:
        result['binary']=ladder.binary(r,c,A)
    return result

# Separate sorts prevent a controller from reading a forgotten vector, and
# keep a masked optimum distinct from an ordinary X28 margin computation.
OPS = {
    'ladder': ('rows','addresses',('width','bound','period','floor')),
    'rankladder': ('rows','addresses',('width','bound','period','floor')),
    'opengrid': ('rows','addresses',('width','bound','period','floor')),
    'relabel': ('addresses','assignment',('preserve',)),
    'seal': ('assignment','guarded',()),
    'shed': ('guarded','reports',()),
    'levels': ('guarded','reading',()),
    'chord': ('guarded','reading',()),
    'profile': ('eligible','reading',()),
}


def step(op,args,data,receipt,digest,trace):
    if op in ('ladder','rankladder','opengrid'):
        return build(data,*args,variant=op)
    if op=='relabel':
        receipt['world']=args[0]
        return data.rotate(args[0])
    if op=='seal':
        p=data.report()
        receipt['sealed']=digest(p)
        return p
    if op=='shed':
        p=ladder.forget(data)
        receipt['discarded']=['closed','open']
        receipt['reports']=digest([(0,p)])
        return [(0,p)]
    if op=='profile':
        answers=[(k,audit(ladder.plain(p))) for k,p in data]
        receipt.update(eligible=len(answers),value=sum(r['value'] for k,r in answers),
                       hits=sum(r['value']>0 for k,r in answers))
        if trace:
            receipt['profiles']=answers
        return
    if op not in ('levels','chord'):
        raise ValueError('unknown ladder instruction')
    result=audit(data)
    receipt.update(value=result['value'],binary=result['binary'],
                   raw_floor=result['raw_floor'],active_floor=result['active_floor'])
    receipt['support']=ladder.inspect_support(data,result['certificate'])
    if trace:
        receipt.update(report=data,certificate=result['certificate'])
    if op=='chord':
        details=ladder.path(data)
        if details['moving']!=len(receipt['support']['movable']):
            raise ArithmeticError('chord and residual support differ')
        if details['value']!=result['value']:
            raise ArithmeticError('chord and residual-flow answers differ')
        if not trace:
            details.pop('ends')
        receipt['chord']=details
