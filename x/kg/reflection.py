"""One label vector for both orientations. Only its upper-half bits can change.

The observation fixes the complete lower half, all positions outside the
common rough core, and upper totals on (interval, residue) inside the core.
The two endpoint vectors are assignments on those addresses, not primes.
"""
import hashlib
from math import isqrt


def fingerprint(a):
    return hashlib.sha256(a.tobytes()).hexdigest()


class Source:
    def __init__(self,n,k):
        try:
            import numpy as np
        except ImportError as exc:
            raise ValueError('arithmetic experiment needs NumPy') from exc
        if type(n)!=int or not 4096<=n<=2**25 or n%2 or type(k)!=int or k not in (6,8):
            raise ValueError('need even N in range and k=6 or 8')
        self.n,self.k=n,k
        prime=np.ones(n,dtype=np.bool_)
        prime[:2]=False
        rough=np.ones(n,dtype=np.bool_)
        for i in range(2,isqrt(n)+1):
            if prime[i]:
                prime[i*i::i]=False
                if i**k<=n:
                    rough[::i]=False
        # Original addresses and both labels are kept in increasing x order.
        x=np.arange(isqrt(n)+1,n//2,dtype=np.int64)
        self.x=x[rough[x]&rough[n-x]]
        self.prime=prime

    def lock(self,q):
        import numpy as np
        if type(q)!=int or not 1<=q<=2**18:
            raise ValueError('invalid modulus')
        x,n=self.x,self.n
        # Three fixed bands, not data-dependent boundaries.
        g=(4*x>=n).astype(np.int64)+(32*x>=9*n)
        labels=g*q+x%q
        return Partition(self,q,labels)


class Partition:
    def __init__(self,source,q,key):
        import numpy as np
        self.source,self.key,self.q=source,key,q
        self.a=source.prime[source.x]
        self.b=source.prime[source.n-source.x]
        self.m,self.l,self.r=self.hist(np.ones_like(self.a)),self.hist(self.a),self.hist(self.b)

    def hist(self,mask):
        import numpy as np
        return np.bincount(self.key[mask],minlength=3*self.q).astype('<i8')

    def vector(self,maximize):
        import numpy as np
        # Merge the lower labels and public counts only after taking the margins.
        score=~self.a if maximize else self.a
        order=np.argsort(2*self.key+score,kind='stable')
        k=self.key[order]
        rank=np.arange(len(k))-(self.m.cumsum()-self.m)[k]
        bits=self.source.prime.copy()
        bits[self.source.n-self.source.x[order]]=rank<self.r[k]
        return bits

    def check(self,bits):
        import numpy as np
        src=self.source
        right=src.n-src.x
        if bits.shape!=src.prime.shape or bits.dtype!=src.prime.dtype:
            raise ValueError('invalid bit vector')
        change=bits!=src.prime
        changed=int(change.sum())
        change[right]=False
        if change.any() or not np.array_equal(self.hist(bits[right]),self.r):
            raise ValueError('fixed label or marginal changed')
        # Every possible prime pair in the specified half-interval is in the core.
        lo=isqrt(src.n)+1
        pp=int(np.count_nonzero(bits[lo:src.n//2]&bits[src.n-lo:src.n//2:-1]))
        return dict(pairs=pp,changed=changed,sha256=fingerprint(bits))

    def compare(self):
        import numpy as np
        low=np.maximum(0,self.l+self.r-self.m)
        high=np.minimum(self.l,self.r)
        choices=dict(real=self.check(self.source.prime),avoid=self.check(self.vector(False)),
                     align=self.check(self.vector(True)))
        if choices['avoid']['pairs']!=low.sum() or choices['align']['pairs']!=high.sum():
            raise ArithmeticError('nonattaining assignment')
        return dict(n=self.source.n,k=self.source.k,q=self.q,
                    addresses=len(self.a),occupied=int(np.count_nonzero(self.m)),
                    forced_cells=int(np.count_nonzero(low)),
                    slack=int((self.m-self.l-self.r)[self.m>0].min()) if len(self.a) else None,
                    capacities=fingerprint(self.m),left=fingerprint(self.l),right=fingerprint(self.r),
                    worlds=choices)


OPS={
    'reflect':('start','halfinterval',('reflectionN','roughness')),
    'periodcuts':('halfinterval','reading',('crossbase','crossbase','crossbase')),
    'independent':('halfinterval','reading',('modulus','modulus')),
    'cross':('halfinterval','reading',('crossbase',)),
    'residues':('halfinterval','partition',('modulus',)),
    'endpoints':('partition','reading',()),
}


def step(op,args,data,receipt):
    if op=='reflect':
        return Source(*args)
    if op=='periodcuts':
        receipt.update(world='row cut audit',verified=cuts(data,*args))
        return
    if op=='independent':
        receipt.update(world='fractional feasibility',verified=independent(data,*args))
        return
    if op=='cross':
        receipt.update(world='joint upper labels',verified=Cross(data).evaluate(*args))
        return
    if op=='residues':
        return data.lock(*args)
    if op=='endpoints':
        receipt.update(world='same-address assignments',verified=data.compare())
        return
    raise ValueError('unknown reflection instruction')

def allocate(m,free,row,col):
    """Batches of two-row tables. No original within-cell right counts."""
    import numpy as np
    if any(x.dtype.kind!='i' or np.any(x<0) for x in (m,free,row,col)) or \
            m.ndim!=3 or m.shape[1]!=2 or m.shape!=free.shape or \
            row.shape!=m.shape[:2] or col.shape!=(len(m),m.shape[2]) or \
            np.any(free>m) or np.any(row.sum(1)!=col.sum(1)):
        raise ValueError('bad demands or available cells')
    lo=np.maximum(0,col-m[:,1])
    hi=np.minimum(m[:,0],col)
    if np.any(lo>hi) or np.any(row[:,0]<lo.sum(1)) or np.any(row[:,0]>hi.sum(1)):
        raise ValueError('infeasible demands')
    a,b=free[:,0],col-free[:,1]
    u=np.maximum(lo,np.minimum(a,b))
    v=np.minimum(hi,np.maximum(a,b))
    h=np.maximum(b-a,0).sum(1)
    below=u.sum(1)-row[:,0]
    above=row[:,0]-v.sum(1)
    # Choose a vector within the minimizing intervals, then pay unit cost
    # outside only when the row total is beyond the sum of those intervals.
    start=np.where((below>0)[:,None],lo,np.where((above>0)[:,None],v,u))
    end=np.where((below>0)[:,None],u,np.where((above>0)[:,None],hi,v))
    step=end-start
    needed=(row[:,0]-start.sum(1))[:,None]-(step.cumsum(1)-step)
    first=start+np.clip(needed,0,step)
    choice=np.stack((first,col-first),axis=1)
    price=h+np.maximum(0,np.maximum(below,above))
    if np.any(choice>m) or np.any(choice<0) or np.any(choice.sum(2)!=row) or \
            np.any(np.maximum(0,choice-free).sum((1,2))!=price):
        raise ArithmeticError('inconsistent joint allocation')
    return price,choice


class Cross:
    """Periods 2g and 3g on the same upper bits. Keep the finer counts hidden."""
    def __init__(self,source):
        import numpy as np
        self.source=source
        x=source.x
        self.band=(4*x>=source.n).astype(np.int64)+(32*x>=9*source.n)
        self.safe=~source.prime[x]
        self.right=source.prime[source.n-x]

    def evaluate(self,g,verify=True):
        import numpy as np
        if type(g)!=int or not 1<=g<=32768:
            raise ValueError('invalid common divisor')
        s=self.source
        block=self.band*g+s.x%g
        digit=s.x//g
        key=6*block+3*(digit%2)+digit%3
        def hist(indices):
            return np.bincount(indices,minlength=18*g).reshape(-1,2,3)
        m,free,truth=hist(key),hist(key[self.safe]),hist(key[self.right])
        row,col=truth.sum(2),truth.sum(1)
        def deficit(x,y):
            return int(np.maximum(0,x-y).sum())
        left,right=deficit(row,free.sum(2)),deficit(col,free.sum(1))
        if not verify and (left or right):
            return None
        price,choice=allocate(m,free,row,col)
        value=int(price.sum())
        fine=deficit(truth,free)
        if not max(left,right)<=value<=fine:
            raise ArithmeticError('incorrect order of observation families')
        out=dict(g=g,alone=[left,right],joint=value,lcm=fine)
        if value>max(left,right):
            for h in np.flatnonzero(price):
                if price[h]>max(deficit(row[h],free[h].sum(1)),deficit(col[h],free[h].sum(0))):
                    out['witness']=dict(band=int(h//g),residue=int(h%g),safe=free[h].tolist(),
                                        row=row[h].tolist(),col=col[h].tolist(),
                                        choice=choice[h].tolist(),value=int(price[h]))
                    break
        if verify:
            order=np.argsort(2*key+~self.safe,kind='stable')
            k=key[order]
            rank=np.arange(len(key))-(m.cumsum()-m.ravel())[k]
            bits=s.prime.copy()
            bits[s.n-s.x[order]]=rank<choice.ravel()[k]
            for q,v in zip((2*g,3*g,6*g),(left,right,fine)):
                group=s.lock(q)
                if group.check(group.vector(False))['pairs']!=v:
                    raise ArithmeticError('one-period reading differs')
                if q!=6*g:
                    proof=group.check(bits)
                    if proof['pairs']!=value:
                        raise ArithmeticError('same-vector witness differs')
                    out['assignment']=proof
        return out

def independent(source,p,q):
    """A sufficient zero certificate. Failure has no implication for positivity."""
    from math import gcd
    import numpy as np
    if any(type(z)!=int or z<=0 for z in (p,q)):
        raise ValueError('expected two periods')
    g=gcd(p,q)
    a,b=p//g,q//g
    if a*q>2**18:
        raise ValueError('joint refinement too large')
    x=source.x
    hi=source.prime[source.n-x]
    band=(4*x>=source.n).astype(np.int64)+(32*x>=9*source.n)
    block=band*g+x%g
    i,j=(x//g)%a,(x//g)%b
    def hist(key,mask,shape):
        return np.bincount(key[mask],minlength=int(np.prod(shape))).reshape(shape)
    r=hist(block*a+i,hi,(3*g,a))
    c=hist(block*b+j,hi,(3*g,b))
    free=hist((block*a+i)*b+j,~source.prime[x],(3*g,a,b))
    total=r.sum(1)
    if np.any(total!=c.sum(1)):
        raise ArithmeticError('different demand totals')
    # Inputs are bounded by 2**25. Compare products exactly in signed int64.
    excess=r[:,:,None]*c[:,None,:]-total[:,None,None]*free
    bad=int(np.count_nonzero(excess>0))
    return dict(periods=[p,q],gcd=g,lcm=a*q,overloaded=bad,
                max_excess=max(0,int(excess.max())),
                verdict='unknown' if bad else 'zero-attainable')

def cuts(source,first,last,stride):
    """Independent decision by row cuts, without optimizing the overlap value.

    Index directly by residues modulo 6g. In the two-row transportation
    problem, the empty and full cuts are automatic once columns fit.
    """
    import numpy as np
    if any(type(z)!=int or not 1<=z<=32768 for z in (first,last,stride)) or \
            last<first or (last-first)%stride or (last-first)//stride>=256:
        raise ValueError('expected 1..256 common divisors')
    n,x=source.n,source.x
    share=x[source.prime[n-x]]
    safe=x[~source.prime[x]]
    def band(z):
        return (4*z>=n).astype(np.int64)+(32*z>=9*n)
    b1,b2=band(share),band(safe)
    eligible=0
    found=[]
    for g in range(first,last+1,stride):
        def table(z,b):
            # Axis order is band, common residue, mod-2 digit, mod-3 digit.
            hist=np.bincount(b*(6*g)+z%(6*g),minlength=18*g)
            return hist.reshape(3,6,g).transpose(0,2,1)[:,:,[0,4,2,3,1,5]].reshape(-1,2,3)
        demand,C=table(share,b1),table(safe,b2)
        r,c=demand.sum(2),demand.sum(1)
        if np.any(r>C.sum(2)) or np.any(c>C.sum(1)):
            continue
        eligible+=1
        if np.any(r>np.minimum(C,c[:,None,:]).sum(2)):
            found.append(g)
    return dict(eligible=eligible,successes=found,separated=int(bool(found)))
