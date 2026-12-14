"""An order-preserving family of actual X30 questions on one sum at a time."""
from learn import HERE, plan, f, read, digest
import numpy as np
import reflection

SPEC = plan['periods']
MODEL = read(HERE/'model.json')
POLICY, CODE = MODEL['policy'], MODEL['code']
if digest(HERE/'model.json') != 'ed2c18014e4352999fa2278b0a706a2cf8e7ac35ca07513f466d0aabbaf13f66' or \
        digest(HERE/'plan.json') != MODEL['plan']:
    raise ValueError('unfrozen policy or test grid')
first,last,stride = SPEC['g']
AXES = [['down',SPEC['k']], ['divides',list(range(first,last+1,stride))], ['up',SPEC['depth']]]
ORDER = f.Order.grid(AXES)
BATCHES = [[n+d for d in SPEC['offsets']] for n in SPEC['bases']]


def band(x, n, depth):
    t = 1 << depth
    return np.where(4*x < n, t*4*x//n, np.where(32*x < 9*n,
                     t+t*(32*x-8*n)//n, 2*t+t*(32*x-9*n)//(7*n)))


def rotate(key):
    sort = np.argsort(key,kind='stable')
    start = np.r_[0,np.flatnonzero(np.diff(key[sort]))+1]
    pos = np.arange(len(key))-1
    pos[start] = np.r_[start[1:],len(key)]-1
    take = np.empty_like(sort)
    take[sort] = sort[pos]
    if not np.array_equal(key,key[take]) or np.any(take == np.arange(len(take))):
        raise ValueError('stratum mismatch or unshifted address')
    return take


class Sample:
    def __init__(self, n, control=False):
        src = reflection.Source(n,8)
        self.n = n
        x = src.x
        smaller = reflection.Source(n,6).x
        keep = np.zeros(len(x),dtype=bool)
        keep[np.searchsorted(x,smaller)] = True
        if not np.array_equal(x[keep],smaller):
            raise ValueError('crossed sieves')
        left, right = src.prime[x], src.prime[n-x]
        self.failed = None
        self.invalid_count = 0
        if control:
            # Keep the original intervention and record its first illegal address.
            key = x%210+210*keep
            invalid = np.zeros(len(x),dtype=bool)
            for prime in range(2,len(src.prime)):
                if prime**6 > n:
                    break
                if src.prime[prime]:
                    invalid |= (n-x)%prime == 0
            old = rotate(key)
            bad = left & right[old] & ~keep
            self.failed = dict(broken=int(np.sum(right[old] & invalid)), pairs=int(bad.sum()))
            if bad.any():
                i = int(np.flatnonzero(bad)[0])
                self.failed['first'] = [int(x[i]),n-int(x[i]),int(x[old[i]]),n-int(x[old[i]])]
            new = rotate(key+420*invalid)
            right = right[new]
            self.invalid_count = int(np.count_nonzero(right & invalid))
            if self.invalid_count:
                raise ValueError('moved a right label to an excluded complement')

        if np.any(left & right & ~keep):
            raise ValueError('a deleted position may itself be a pair')
        self.data = {8:(x,left,right),6:(x[keep],left[keep],right[keep])}
        self.stats = dict(n=n,control=control,raw_pairs=int((left & right).sum()),
                          sizes=[len(x),len(smaller)],right=reflection.fingerprint(right),original_control=self.failed)
        # Within each core, band totals may depend on the world. The permutation
        # and the admissibility of right labels are fixed before any queries.
        self.packed = {}
        for k,(x,l,r) in self.data.items():
            b = band(x,n,3)
            self.packed[k] = (np.r_[x[~l],x[r]],np.r_[b[~l],b[r]+24])


def table(h, blocks, g):
    # CRT: residues 0,4,2 below row 0; 3,1,5 below row 1.
    return h.reshape(2,blocks,6,g).transpose(0,1,3,2).reshape(2,-1,6)[:,:,[0,4,2,3,1,5]].reshape(2,-1,2,3)


def signature(safe, demand):
    r, c = demand.sum(2), demand.sum(1)
    a, b = int(np.any(r>safe.sum(2))), int(np.any(c>safe.sum(1)))
    joint = a or b or int(np.any(r > np.minimum(safe,c[:,None,:]).sum(2)))
    return f'{a}{b}{joint}'


class Queries:
    """Full scan and adaptive scan use this same optional fine-cell cache."""
    def __init__(self, sample, rollup=True):
        self.sample, self.rollup = sample, rollup
        self.cache = {}
        self.calls = self.visits = 0

    def __call__(self, i):
        k,g,d = ORDER.points[i]
        x,b = self.sample.packed[k]
        blocks = 3 << d
        self.calls += 1
        if self.rollup:
            top = (last//g)*g
            if (k,top) not in self.cache:
                self.visits += len(x)
                self.cache[k,top] = np.bincount(b*(6*top)+x%(6*top),minlength=48*6*top)
            h = self.cache[k,top].reshape(2*blocks,8 >> d,top//g,6*g).sum((1,2))
        else:
            self.visits += len(x)
            h = np.bincount((b >> (3-d))*(6*g)+x%(6*g),minlength=2*blocks*6*g)
        return CODE[signature(*table(h,blocks,g))]


def independent(sample, point):
    """No cache, no row-cut implementation. Recompute X30's integer allocation."""
    k,g,d = point
    x,l,r = sample.data[k]
    edges = [((b-a)*i+(a<<d))*sample.n for a,b in ((0,8),(8,9),(9,16))
             for i in range(1,(1<<d)+1)]
    piece = np.searchsorted(edges, (32 << d)*x, side='right')
    key = 6*(piece*g+x%g)+3*((x//g)%2)+(x//g)%3
    def counts(index):
        return np.bincount(index,minlength=(18*g)<<d).reshape(-1,2,3)
    m, C, D = counts(key), counts(key[~l]), counts(key[r])
    rows, cols = D.sum(2), D.sum(1)
    one = [int(np.maximum(a-b,0).sum()) for a,b in ((rows,C.sum(2)),(cols,C.sum(1)))]
    if any(one):
        return 2, one, None
    p, allocation = reflection.allocate(m,C,rows,cols)
    if not np.any(p):
        return 0, one, None
    j = int(np.flatnonzero(p)[0])
    return 1, one, dict(n=sample.n, point=list(point), block=j, band=j//g, residue=j%g,
                        m=m[j].tolist(),safe=C[j].tolist(),row=rows[j].tolist(),col=cols[j].tolist(),
                        paid=int(p[j]),assignment=allocation[j].tolist(),total=int(p.sum()))
