"""Find the short-arm profile and independently impose disjoint four-site windows."""
from scipy.sparse import csc_matrix, hstack, eye, vstack
from search import scale, np, LinearConstraint, milp, linprog, Model, dump
from model import read


class Relaxation:
    def __init__(self,m,sites):
        self.m,self.sites = m,sites
        if sites:
            self.addr = sorted((a,i) for i,group in enumerate(m.ids) for a in group)
            col = [i for a,i in self.addr]
            g = np.array(m.g)[col]
            self.c = np.ones(len(col),dtype=int)
            A = np.array(m.A)[:,col]
            self.left = sorted(set(a+210*i for a,j in self.addr for i in range(4)))
            B = np.array([[int(u-a in (0,210,420,630)) for a,j in self.addr] for u in self.left])
            self.cap = np.ones(len(B))
        else:
            g,A,self.c = map(np.array,(m.g,m.A,m.c))
            B = np.eye(m.n)
            self.cap = self.c
        self.E = csc_matrix(np.c_[A,-A])
        self.C = csc_matrix(np.r_[np.c_[B,B],np.ones((1,2*len(g)))])
        self.f = -np.r_[g,-g]
        self.b = np.zeros(len(A))

    def lower(self,k):
        rhs = np.r_[self.cap,2*k]
        sol = milp(self.f,integrality=1,constraints=[LinearConstraint(self.E,self.b,self.b),
                   LinearConstraint(self.C,np.r_[self.cap*0,2*k],rhs)],options={'mip_rel_gap':0.})
        assert sol.success
        a,b = np.rint(sol.x).astype(int).reshape(2,-1)
        d = -int(round(sol.fun))
        if self.sites:
            return d,[[x for take,(x,i) in zip(s,self.addr) if take] for s in (a,b)]
        z = (a-b).tolist()
        l,h,value = self.m.validate(z)
        assert value==d and l<=k<=h
        return d,z

    def solve(self,k,lo,hi):
        rhs = np.r_[self.cap,2*k]
        r = linprog(self.f,A_ub=self.C,b_ub=rhs,A_eq=self.E,b_eq=self.b,bounds=np.c_[lo,hi])
        if r.status==2:
            # A capped dual gives a finite separating price on an infeasible branch.
            ne,nc = self.E.shape[0],self.C.shape[0]
            mat = vstack([self.E,-self.E,self.C])
            cost = np.r_[self.f,np.full(2*ne+nc,1000)]
            extra = np.zeros((len(cost)-len(lo),2))
            extra[:,1] = np.inf
            soft = linprog(cost,A_ub=hstack([mat,-eye(mat.shape[0])]),b_ub=np.r_[self.b,self.b,rhs],
                           bounds=np.r_[np.c_[lo,hi],extra])
            assert soft.success
            dual = -soft.ineqlin.marginals
            alpha = dual[:ne]-dual[ne:2*ne]
            cost = dual[2*ne:]
            r = soft
        else:
            assert r.success
            alpha,cost = -r.eqlin.marginals,-r.ineqlin.marginals
        pack = scale(np.r_[cost[-1],alpha,cost[:-1] if self.sites else []])
        den,mu = pack[:2]
        col = pack[2:83]
        cell = [[u,q] for u,q in zip(self.left,pack[83:]) if q] if self.sites else []
        return -r.fun,r.x[:len(lo)],[den,mu,col,cell]

    def bound(self,k,target):
        def visit(lo,hi):
            ub,v,prices = self.solve(k,lo,hi)
            if ub<target+1-1.e-6:
                return prices
            j = int(np.argmax(abs(v-np.rint(v))))
            assert abs(v[j]-round(v[j]))>1.e-6
            d = int(v[j])
            a,b = hi.copy(),lo.copy()
            a[j],b[j] = d,d+1
            return [j,d,visit(lo,a),visit(b,hi)]
        return visit(self.f*0,np.r_[self.c,self.c])


def run(m,tail=None):
    # Short interval ends at saturation. A maximizing signed solution also certifies
    # every arm size between its positive mass and its last admissible padding.
    last = {'real':100,'rolled':30}[m.tag]
    r = Relaxation(m,False)
    short = {}
    seeds = []
    for k in range(1,last+1):
        gap,z = r.lower(k)
        seeds.append(z)
        short[str(k)] = dict(gap=gap,tree=r.bound(k,gap))
    plateau = r.bound(355,gap)
    if tail is None:
        tail = read('tail-'+m.tag)
    seeds.extend(tail['seeds'])
    if m.tag=='rolled':
        seeds.append(r.lower(333)[1])
    top = {}
    for z in seeds:
        i,j,d = m.validate(z)
        for k in range(max(1,i),j+1):
            if k not in top or (d, j, -i)>top[k][0]:
                top[k] = ((d,j,-i),z)
    used = []
    for k in sorted(top):
        if not used or top[k][1]!=used[-1]:
            used.append(top[k][1])
    print(m.tag,len(used),max(top),max((v[0][0]/k,k) for k,v in top.items()))
    return dict(sha=m.sha,short=short,plateau=plateau,seeds=used)


def packed():
    r = Relaxation(Model('real'),True)
    d,arms = r.lower(18)
    assert d==22
    # Two integer sizes survive the price tests on starts alone before 21.
    # For k>=21 the same affine price works all the way through 355.
    return dict(arms=arms,at17=r.bound(17,20),at20=r.bound(20,24),ray=r.bound(21,25))


def zero(m,stat,k):
    # Pay once per word with a linear combination of the 81 visible monomials.
    g = np.array(m.g)
    w = (g>0).astype(int) if stat=='positive' else g
    A = np.array(m.A).T
    mat = np.c_[-A,np.zeros(m.n)]
    other = np.c_[A[g==0],-np.ones(sum(g==0))]
    lp = linprog(np.r_[np.zeros(81),1],A_ub=np.r_[mat,other],
                 b_ub=np.r_[-w,np.zeros(len(other))],bounds=(None,None))
    assert lp.success
    price = scale(lp.x)
    r = Relaxation(m,m.tag=='real')
    n = len(r.c)
    g = r.f[n:]
    wt = (g>0).astype(int) if stat=='positive' else g
    hi = np.r_[r.c,r.c*(g==0)]
    from scipy.optimize import Bounds
    sol = milp(np.r_[-wt,g*0],integrality=1,bounds=Bounds(hi*0,hi),
               constraints=[LinearConstraint(r.E,r.b,r.b),
                            LinearConstraint(r.C,np.r_[r.cap*0,2*k],np.r_[r.cap,2*k])],
               options={'mip_rel_gap':0.})
    assert sol.success
    a,b = np.rint(sol.x).astype(int).reshape(2,-1)
    if r.sites:
        arms = [[x for take,(x,i) in zip(v,r.addr) if take] for v in (a,b)]
    else:
        from verify import materialize
        arms = materialize(m,(a-b).tolist(),k)
    return dict(price=price,arms=arms)


def zeros():
    return {tag:{s:zero(Model(tag),s,k) for s,k in zip(('positive','pairs'),sizes)}
            for tag,sizes in [('real',(10,12)),('rolled',(3,3))]}

def floors(m):
    from itertools import product
    # Allow all binary pairs, independently of their occurrence as physical windows.
    words = list(product(range(16),repeat=2))
    v = np.array([m.c[m.words.index(w)] if w in m.words else 0 for w in words])
    cost = np.array([(x&y).bit_count() for x,y in words])
    doc = []
    for order in range(1,5):
        A = np.array([[int(x&u==u and y&v==v) for x,y in words]
                      for u,v in words if not u&v and (u|v).bit_count()<=order])
        b = A@v
        lp = linprog(cost,A_eq=A,b_eq=b)
        sol = milp(cost,integrality=1,constraints=LinearConstraint(A,b,b))
        assert sol.success and lp.success
        doc.append(dict(price=scale(lp.eqlin.marginals),
                        counts=[[x,y,round(float(a))] for (x,y),a in zip(words,sol.x) if a>.5]))
    return doc


def continuous():
    m = Model('real')
    r = Relaxation(m,False)
    out = []
    for k in range(1,100):
        _,x,p = r.solve(k,r.f*0,np.r_[r.c,r.c])
        out.append([p[:3],scale(x[:m.n]-x[m.n:])])
    return out


if __name__=='__main__':
    from pathlib import Path
    import sys
    from search import tail
    binary,out = sys.argv[1:]
    dest = Path(out)
    dest.mkdir(exist_ok=False)
    def write(name,data):
        (dest/(name+'.json')).write_text(dump(data)+'\n')
    docs = {}
    for tag in ('rolled','real'):
        m = Model(tag)
        odd = tail(binary,m)
        write('tail-'+tag,odd)
        write('front-'+tag,run(m,odd))
        docs[tag] = floors(m)
    write('packed',packed())
    write('zero',zeros())
    write('floors',docs)
    write('continuous',continuous())
