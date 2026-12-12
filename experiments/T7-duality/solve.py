"""Outer LP, full order-one moment SDP, and inner target-free rank-one search."""
from dataclasses import dataclass
import warnings
import numpy as np
from scipy import sparse
from scipy.optimize import linprog, minimize


def split_rows(matrix, lo, hi, labels):
    eq = np.flatnonzero(lo == hi)
    up = np.flatnonzero(np.isfinite(hi) & (lo != hi))
    low = np.flatnonzero(np.isfinite(lo) & (lo != hi))
    return (sparse.vstack((matrix[up], -matrix[low]),format="csr"), np.r_[hi[up],-lo[low]],
            matrix[eq], hi[eq], [labels[i]+".hi" for i in up]+[labels[i]+".lo" for i in low],
            [labels[i] for i in eq])


@dataclass
class Fit:
    method: str
    status: str
    value: float = np.nan
    lower: float = np.nan
    violation: float = np.nan
    x: object = None
    y: object = None
    dual: object = None
    eigen: float = np.nan


def boxes(pairs, n, names=False, nodes=None):
    """Sparse product bounds, plus the middle tangent to the diagonal squares."""
    p = len(pairs)
    a,b = pairs.T
    i = np.arange(p)
    left = sparse.csr_matrix((np.ones(p),(i,a)),shape=(p,n))
    right = sparse.csr_matrix((np.ones(p),(i,b)),shape=(p,n))
    eye = sparse.eye(p,format="csr")
    diff = a != b
    diag = ~diff
    F = sparse.vstack((sparse.hstack((-left,eye)), sparse.hstack((-right[diff],eye[diff])),
                       sparse.hstack((left+right,-eye)), sparse.hstack((left[diag],-eye[diag]))),
                      format="csr")
    rhs = np.r_[np.zeros(p+sum(diff)),np.ones(p),np.full(sum(diag),0.25)]
    labels = []
    if names:
        for name,group in (("Y<=x",pairs),("Y<=z",pairs[diff]),("RLT",pairs),("tangent",pairs[diag])):
            labels.extend(f"{name}.{nodes[j]}.{nodes[k]}" for j,k in group)
    return F,rhs,labels


def outer_lp(lib, pack, keep_dual=False):
    n = len(lib.nodes)
    D = sparse.diags(1/pack.scales)
    matrix = D @ sparse.hstack((pack.A,pack.B),format="csr")
    F,b,H,d,labels,enames = split_rows(matrix,pack.lo/pack.scales,pack.hi/pack.scales,
                                        [r.name for r in pack.rows])
    B,rhs,blabels = boxes(pack.pairs,n,keep_dual,lib.nodes)
    F,b = sparse.vstack((F,B),format="csr"),np.r_[b,rhs]
    c = pack.cost/lib.hl
    res = linprog(c,A_ub=F,b_ub=b,A_eq=H,b_eq=d,bounds=(0,1),method="highs",
                  options={"primal_feasibility_tolerance":1e-9,"dual_feasibility_tolerance":1e-9})
    if not res.success:
        return Fit("LP","infeasible" if res.status == 2 else res.message)
    lam = np.minimum(res.ineqlin.marginals,0)
    nu = res.eqlin.marginals
    slack = c - F.T@lam - H.T@nu
    lower = (b@lam + d@nu + np.minimum(slack,0).sum())*lib.hl
    dual = []
    if keep_dual and res.fun > 1e-8:
        labels += blabels
        for group,ids,ys,bs in (("inequality",labels,lam,b),("equality",enames,nu,d)):
            dual.extend((group,name,float(v),float(t),float(v*t))
                        for name,v,t in zip(ids,ys,bs) if abs(v)>1e-11)
        allvars = ([f"x.{i}" for i in lib.nodes] +
                   [f"Y.{lib.nodes[a]}.{lib.nodes[b]}" for a,b in pack.pairs])
        dual.extend(("box.upper",name,float(s),1.,float(s))
                    for name,s in zip(allvars,slack) if s < -1e-11)
    x,y = res.x[:n],res.x[n:]
    violation = max(np.max(pack.violation(pack.values(x,y))/pack.scales,initial=0),
                    np.max(F@res.x-b,initial=0),np.max(abs(H@res.x-d),initial=0))
    return Fit("LP","optimal",res.fun*lib.hl,lower,violation,x,y,dual)


def full_sdp(lib, pack, keep_dual=False, *, max_iters=30000):
    import cvxpy as cp
    n = len(lib.nodes)
    x = cp.Variable(n)
    Y = cp.Variable((n,n),symmetric=True)
    col = cp.reshape(x,(n,1),order="C")
    Z = cp.bmat([[np.ones((1,1)),col.T],[col,Y]])
    ij = pack.pairs
    y = Y[ij[:,0],ij[:,1]] if len(ij) else np.array([])
    rows = (sparse.diags(1/pack.scales)@pack.A)@x
    if len(ij):
        rows = rows + (sparse.diags(1/pack.scales)@pack.B)@y
    lo,hi = pack.lo/pack.scales,pack.hi/pack.scales
    up = np.flatnonzero(np.isfinite(hi) & (lo!=hi))
    low = np.flatnonzero(np.isfinite(lo) & (lo!=hi))
    eq = np.flatnonzero(lo==hi)
    psd = Z >> 0
    constraints = [psd, x>=0,x<=1,Y>=0,Y<=col,Y>=col+col.T-1,cp.diag(Y)>=x-0.25]
    arithmetic = []
    for ids,bound,sense,tag in ((up,hi,1,"hi"),(low,lo,-1,"lo"),(eq,hi,0,"eq")):
        if len(ids):
            con = rows[ids]==bound[ids] if sense==0 else sense*rows[ids]<=sense*bound[ids]
            constraints.append(con)
            arithmetic.append((ids,con,tag))
    cost = pack.cost[n:]/lib.hl @ y if len(ij) else cp.Constant(0.)
    prob = cp.Problem(cp.Minimize(cost),constraints)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver="SCS",eps=2e-7,max_iters=max_iters,verbose=False)
    if x.value is None:
        return Fit("SDP",prob.status)
    a,b = ij.T
    yy = Y.value[a,b]
    mineig = np.linalg.eigvalsh(Z.value)[0]
    violation = max(0.,-mineig, -np.min(Y.value), np.max(Y.value-x.value[:,None]),
                    np.max(x.value[:,None]+x.value[None,:]-1-Y.value),
                    np.max(pack.violation(pack.values(x.value,yy))/pack.scales))
    dual = None
    if keep_dual and prob.value > 1e-6:
        dual = {"arithmetic": [(pack.rows[i].name,tag,float(val)) for ids,con,tag in arithmetic
                                for i,val in zip(ids,con.dual_value) if abs(val)>1e-7],
                "Z_dual":psd.dual_value, "Y":Y.value,
                "cone_bounds":[c.dual_value for c in constraints[1:7]]}
    info = prob.solver_stats.extra_stats["info"]
    return Fit("SDP",prob.status,prob.value*lib.hl,info["dobj"]*lib.hl,violation,x.value,yy,dual,mineig)


def independent_mask(lib,rng):
    n = len(lib.nodes)
    allowed = np.ones(n,dtype=bool)
    adj = [[] for _ in range(n)]
    for a,b in lib.edges:
        if a==b:
            allowed[a] = False
        else:
            adj[a].append(b)
            adj[b].append(a)
    for a in rng.permutation(n):
        if allowed[a]:
            allowed[adj[a]] = False
    return allowed


def grouped_witness(lib, pack, tries=6, seed=1291, groups=48):
    """Fit rank-one weights on an independent support; group parameters for scale."""
    from scipy.optimize import least_squares
    from hierarchy import arithmetic
    rng = np.random.default_rng(seed+lib.N)
    n = len(lib.nodes)
    a,b = pack.pairs.T
    eq = np.flatnonzero(pack.lo == pack.hi)
    lower = np.flatnonzero(np.isfinite(pack.lo) & (pack.lo!=pack.hi))
    upper = np.flatnonzero(np.isfinite(pack.hi) & (pack.lo!=pack.hi))
    lo,hi = pack.lo/pack.scales, pack.hi/pack.scales
    D = sparse.diags(1/pack.scales)
    AD,BD = D@pack.A,D@pack.B
    spf,base,_,_,_,_ = arithmetic(lib.X)
    for trial in range(tries):
        allowed = independent_mask(lib,rng)
        if lib.support == "even":
            allowed &= (spf[lib.nodes] > lib.Q) | (base[lib.nodes] > 0)
        idx = np.flatnonzero(allowed)
        if not len(idx):
            continue
        singles = min(len(idx),24)
        labels = np.r_[np.arange(singles),singles+rng.integers(groups,size=len(idx)-singles)]
        _, labels = np.unique(labels,return_inverse=True)
        g = int(max(labels))+1
        G = sparse.csr_matrix((np.ones(len(idx)),(idx,labels)),shape=(n,g))
        A = (AD@G).toarray()
        gl = np.full(n,-1,dtype=int)
        gl[idx] = labels
        use = np.flatnonzero((gl[a] >= 0) & (gl[b] >= 0))
        left = np.minimum(gl[a[use]],gl[b[use]])
        right = np.maximum(gl[a[use]],gl[b[use]])
        uniq,inv = np.unique(left*g+right,return_inverse=True)
        compress = sparse.csr_matrix((np.ones(len(use)),(use,inv)),shape=(len(a),len(uniq)))
        B = (BD@compress).tocsr()
        i,j = uniq//g,uniq%g
        ri = np.arange(len(uniq))
        margin = 1e-5
        def values(z):
            return A@z+B@(z[i]*z[j])
        def fun(z):
            v = values(z)
            return np.r_[v[eq]-hi[eq],np.minimum(0,v[lower]-lo[lower]-margin),
                         np.maximum(0,v[upper]-hi[upper]+margin)]
        def jac(z):
            T = sparse.csr_matrix((np.r_[z[j],z[i]],(np.r_[ri,ri],np.r_[i,j])),
                                  shape=(len(uniq),g))
            J = A+(B@T).toarray()
            v = values(z)
            return np.vstack((J[eq],J[lower]*(v[lower]<lo[lower]+margin)[:,None],
                              J[upper]*(v[upper]>hi[upper]-margin)[:,None]))
        mean = np.clip(lib.X/sum(lib.u[idx]),.08,.88)
        start = np.full(g,mean)
        res = least_squares(fun,start,jac=jac,bounds=(1e-9,1-1e-9),max_nfev=160,
                            ftol=1e-14,xtol=1e-14,gtol=1e-14)
        x = G@res.x
        v = float(np.max(pack.violation(pack.values(x))/pack.scales))
        if v < 1e-10:
            return Fit("rank1","feasible",0.,0.,v,x,x[a]*x[b])
    return Fit("rank1","not_found")


def projected_witness(lib, pack, tries=4, seed=2701):
    """Minimum-norm Newton corrections in the full independent support (short row space)."""
    from hierarchy import arithmetic
    rng = np.random.default_rng(seed+lib.N)
    n = len(lib.nodes)
    a,b = pack.pairs.T
    eq = np.flatnonzero(pack.lo == pack.hi)
    lo,hi = pack.lo/pack.scales,pack.hi/pack.scales
    D = sparse.diags(1/pack.scales)
    A,B = (D@pack.A).tocsr(),(D@pack.B).tocsr()
    rid = np.arange(len(a))
    endpoints = np.zeros(n,dtype=bool)
    for i,j in lib.edges:
        endpoints[[i,j]] = True
    ineq = lo!=hi
    pad = 3e-6
    def defects(x):
        v=A@x+B@(x[a]*x[b])
        ids=np.r_[eq,np.flatnonzero(ineq & (v<lo+pad)),np.flatnonzero(ineq & (v>hi-pad))]
        levels=np.r_[hi[eq],(lo+pad)[ineq & (v<lo+pad)],(hi-pad)[ineq & (v>hi-pad)]]
        return ids,v[ids]-levels
    spf,base,_,_,_,_=arithmetic(lib.X)
    for trial in range(tries):
        allowed = independent_mask(lib,rng)
        if lib.support=="even":
            allowed &= (spf[lib.nodes] > lib.Q) | (base[lib.nodes] > 0)
        x = allowed * np.where(endpoints,.99,.5)
        if lib.support=="even":
            x=allowed*np.clip(lib.X/max(1,sum(lib.u[allowed])),.06,.9)
        idx = np.flatnonzero(allowed)
        for it in range(80):
            ids,r=defects(x)
            err=np.linalg.norm(r)
            if err < 2e-11:
                return Fit("rank1","feasible",0.,0.,np.max(pack.violation(pack.values(x))/pack.scales),
                           x,x[a]*x[b])
            G=sparse.csr_matrix((np.r_[x[b],x[a]],(np.r_[rid,rid],np.r_[a,b])),shape=(len(a),n))
            J=(A[ids]+B[ids]@G)[:,idx].tocsr()
            # Soft weighting keeps the update in the box. Clip trial steps on the boundary.
            weight=np.clip(np.minimum(x[idx],1-x[idx]),.002,.25)
            J=J.multiply(weight).tocsr()
            norms=np.sqrt(np.asarray(J.multiply(J).sum(axis=1)).ravel())
            norms=np.maximum(norms,1e-12)
            J=sparse.diags(1/norms)@J
            gram=(J@J.T).toarray()
            if len(ids) == len(eq):
                coeff=np.linalg.lstsq(gram,-r/norms,rcond=1e-12)[0]
            else:
                # A violated inequality can become slack. Solve the small dual of the
                # minimum-norm correction with one-sided multipliers for these rows.
                signs=np.r_[np.ones(len(eq)),np.sign(r[len(eq):])]
                oriented=signs[:,None]*gram*signs[None,:] + 1e-10*np.eye(len(ids))
                rhs=signs*r/norms
                mult=minimize(lambda z:(0.5*z@(oriented@z)-z@rhs,oriented@z-rhs),
                              np.zeros(len(ids)),jac=True,method="L-BFGS-B",
                              bounds=[(None,None)]*len(eq)+[(0,None)]*(len(ids)-len(eq)),
                              options={"ftol":1e-14,"gtol":1e-12,"maxiter":500}).x
                coeff=-signs*mult
            dx=weight*(J.T@coeff)
            for f in (1.,.5,.25,.125,.0625,.03125,.015625):
                candidate=x.copy()
                candidate[idx]=np.clip(x[idx]+f*dx,0.,1.)
                if np.linalg.norm(defects(candidate)[1]) < err*(1-1e-9):
                    x=candidate
                    break
            else:
                break
    return Fit("rank1","not_found")

